use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;
use memchr::memchr;
use std::collections::VecDeque;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

pub const DEFAULT_BATCH_SIZE: usize = 4096;
const PREREAD_COUNT: usize = 10_000;
const IO_BUF_SIZE: usize = 256 * 1024;

#[derive(Debug, Clone, Copy)]
pub struct RecordMeta {
    pub name_start: u32,
    pub name_end: u32,
    pub seq_start: u32,
    pub seq_end: u32,
    pub comment_start: u32,
    pub comment_end: u32,
    pub qual_start: u32,
    pub qual_end: u32,
    pub phred_offset: i32,
}

/// A batch of FASTQ records backed by a single contiguous byte buffer.
#[derive(Debug, Clone)]
pub struct FastqBatch {
    pub data: Vec<u8>,
    pub records: Vec<RecordMeta>,
}

impl FastqBatch {
    pub fn with_capacity(bytes_cap: usize, recs_cap: usize) -> Self {
        Self {
            data: Vec::with_capacity(bytes_cap),
            records: Vec::with_capacity(recs_cap),
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.records.len()
    }

    #[inline]
    pub fn view(&self, idx: usize) -> RecordView<'_> {
        let m = &self.records[idx];
        let name = &self.data[m.name_start as usize..m.name_end as usize];
        let seq = &self.data[m.seq_start as usize..m.seq_end as usize];
        let comment = &self.data[m.comment_start as usize..m.comment_end as usize];
        let qual = &self.data[m.qual_start as usize..m.qual_end as usize];
        RecordView {
            name,
            seq,
            comment,
            qual,
            head_pos: 0,
            phred_offset: m.phred_offset,
            owned_qual: None,
        }
    }
}

/// Lightweight view of a FASTQ record during trimmer execution.
/// Matches `FastqRecord.java` semantics (`head_pos` tracks cumulative leading trims).
#[derive(Debug, Clone)]
pub struct RecordView<'a> {
    pub name: &'a [u8],
    pub seq: &'a [u8],
    pub comment: &'a [u8],
    pub qual: &'a [u8],
    pub head_pos: usize,
    pub phred_offset: i32,
    /// Only populated when `TOPHRED33` or `TOPHRED64` transforms quality bytes.
    pub owned_qual: Option<Vec<u8>>,
}

impl<'a> RecordView<'a> {
    #[inline]
    pub fn qual_bytes(&self) -> &[u8] {
        match &self.owned_qual {
            Some(v) => v.as_slice(),
            None => self.qual,
        }
    }

    /// Equivalent to `new FastqRecord(base, head_pos, length)`.
    #[inline]
    pub fn subslice(&self, offset: usize, length: usize) -> Result<RecordView<'a>> {
        let available = self.seq.len();
        if offset > available {
            bail!(
                "Attempting invalid trim on {} with length {}: offset {}",
                String::from_utf8_lossy(self.name),
                available,
                offset
            );
        }
        let clamped_len = length.min(available - offset);
        let end = offset + clamped_len;
        let owned_qual = self
            .owned_qual
            .as_ref()
            .map(|v| v[offset..end].to_vec());
        Ok(RecordView {
            name: self.name,
            seq: &self.seq[offset..end],
            comment: self.comment,
            qual: &self.qual[offset..end],
            head_pos: self.head_pos + offset,
            phred_offset: self.phred_offset,
            owned_qual,
        })
    }

    /// Matches `FastqRecord.getQualityAsInteger(boolean zeroNs)`.
    #[inline]
    pub fn quality_as_int(&self, zero_ns: bool, out: &mut Vec<i32>) {
        let qbytes = self.qual_bytes();
        let sbytes = self.seq;
        let offset = self.phred_offset;
        out.clear();
        out.reserve(qbytes.len());
        if zero_ns {
            for (&s, &q) in sbytes.iter().zip(qbytes.iter()) {
                if s == b'N' {
                    out.push(0);
                } else {
                    out.push((q as i32) - offset);
                }
            }
        } else {
            for &q in qbytes {
                out.push((q as i32) - offset);
            }
        }
    }

    /// Serializes as `@name\nseq\n+comment\nqual\n`.
    #[inline]
    pub fn write_to(&self, out: &mut Vec<u8>) {
        out.push(b'@');
        out.extend_from_slice(self.name);
        out.push(b'\n');
        out.extend_from_slice(self.seq);
        out.extend_from_slice(b"\n+");
        out.extend_from_slice(self.comment);
        out.push(b'\n');
        out.extend_from_slice(self.qual_bytes());
        out.push(b'\n');
    }
}

pub struct FastqReader {
    reader: BufReader<Box<dyn Read + Send>>,
    phred_offset: i32,
    qual_histogram: [u64; 256],
    preread: VecDeque<OwnedRecord>,
    line_buf: Vec<u8>,
    eof: bool,
    path_display: String,
}

struct OwnedRecord {
    name: Vec<u8>,
    seq: Vec<u8>,
    comment: Vec<u8>,
    qual: Vec<u8>,
}

impl FastqReader {
    pub fn open(path: &Path, phred_offset: i32) -> Result<Self> {
        let file = File::open(path)
            .with_context(|| format!("Failed to open FASTQ file {}", path.display()))?;
        let name_lower = path
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("")
            .to_ascii_lowercase();

        let boxed: Box<dyn Read + Send> = if name_lower.ends_with(".gz") {
            let buffered = BufReader::with_capacity(IO_BUF_SIZE, file);
            Box::new(MultiGzDecoder::new(buffered))
        } else if name_lower.ends_with(".bz2") || name_lower.ends_with(".zip") {
            bail!(
                "Unsupported compression format for {}: only plain FASTQ and .gz are supported",
                path.display()
            );
        } else {
            Box::new(file)
        };

        let mut this = Self {
            reader: BufReader::with_capacity(IO_BUF_SIZE, boxed),
            phred_offset,
            qual_histogram: [0u64; 256],
            preread: VecDeque::new(),
            line_buf: Vec::with_capacity(1024),
            eof: false,
            path_display: path.display().to_string(),
        };

        if phred_offset == 0 {
            this.preread.reserve(PREREAD_COUNT);
            for _ in 0..PREREAD_COUNT {
                match this.read_one_owned()? {
                    Some(rec) => {
                        for &q in &rec.qual {
                            this.qual_histogram[q as usize] += 1;
                        }
                        this.preread.push_back(rec);
                    }
                    None => break,
                }
            }
        }

        Ok(this)
    }

    /// Matches `FastqParser.determinePhredOffset()` (33..=58 vs 80..=104).
    pub fn determine_phred_offset(&self) -> i32 {
        let mut phred33_total = 0u64;
        let mut phred64_total = 0u64;
        for i in 33..=58 {
            phred33_total += self.qual_histogram[i];
        }
        for i in 80..=104 {
            phred64_total += self.qual_histogram[i];
        }
        if phred33_total == 0 && phred64_total > 0 {
            64
        } else if phred64_total == 0 && phred33_total > 0 {
            33
        } else {
            0
        }
    }

    pub fn set_phred_offset(&mut self, phred_offset: i32) {
        self.phred_offset = phred_offset;
    }

    #[inline]
    fn read_line_stripped(&mut self) -> Result<Option<&[u8]>> {
        self.line_buf.clear();
        let n = self
            .reader
            .read_until(b'\n', &mut self.line_buf)
            .with_context(|| format!("Failed reading FASTQ {}", self.path_display))?;
        if n == 0 {
            return Ok(None);
        }
        // Match Java BufferedReader.readLine() stripping \n or \r\n
        while let Some(&last) = self.line_buf.last() {
            if last == b'\n' || last == b'\r' {
                self.line_buf.pop();
            } else {
                break;
            }
        }
        Ok(Some(&self.line_buf))
    }

    fn read_one_owned(&mut self) -> Result<Option<OwnedRecord>> {
        let name = match self.read_line_stripped()? {
            None => {
                self.eof = true;
                return Ok(None);
            }
            Some(line) => {
                if line.first() != Some(&b'@') {
                    let bad = String::from_utf8_lossy(line).into_owned();
                    bail!("Invalid FASTQ name line in {}: {bad}", self.path_display);
                }
                line[1..].to_vec()
            }
        };

        let seq = match self.read_line_stripped()? {
            Some(line) => line.to_vec(),
            None => bail!(
                "Missing sequence line from record: {}",
                String::from_utf8_lossy(&name)
            ),
        };

        let comment = match self.read_line_stripped()? {
            Some(line) => {
                if line.first() != Some(&b'+') {
                    let bad = String::from_utf8_lossy(line).into_owned();
                    bail!("Invalid FASTQ comment line in {}: {bad}", self.path_display);
                }
                line[1..].to_vec()
            }
            None => bail!(
                "Missing comment line from record: {}",
                String::from_utf8_lossy(&name)
            ),
        };

        let qual = match self.read_line_stripped()? {
            Some(line) => line.to_vec(),
            None => bail!(
                "Missing quality line from record: {}",
                String::from_utf8_lossy(&name)
            ),
        };

        if seq.len() != qual.len() {
            bail!(
                "Sequence and quality length don't match for '{}': {} vs {}",
                String::from_utf8_lossy(&name),
                seq.len(),
                qual.len()
            );
        }

        Ok(Some(OwnedRecord {
            name,
            seq,
            comment,
            qual,
        }))
    }

    /// Reads up to `batch_size` records into a contiguous `FastqBatch`.
    pub fn next_batch(&mut self, batch_size: usize) -> Result<Option<FastqBatch>> {
        let mut batch = FastqBatch::with_capacity(batch_size * 400, batch_size);

        while batch.records.len() < batch_size {
            if let Some(rec) = self.preread.pop_front() {
                push_record_parts(&mut batch, &rec.name, &rec.seq, &rec.comment, &rec.qual, self.phred_offset)?;
                continue;
            }
            if self.eof {
                break;
            }
            if !self.read_one_into_batch(&mut batch)? {
                break;
            }
        }

        if batch.is_empty() {
            Ok(None)
        } else {
            Ok(Some(batch))
        }
    }

    fn read_one_into_batch(&mut self, batch: &mut FastqBatch) -> Result<bool> {
        let base_len = batch.data.len();

        // Line 1: @name
        let Some(name_line) = self.read_line_into_vec(&mut batch.data)? else {
            self.eof = true;
            return Ok(false);
        };
        let (n_raw_start, n_raw_end) = name_line;
        if n_raw_start == n_raw_end || batch.data[n_raw_start] != b'@' {
            bail!(
                "Invalid FASTQ name line in {}: {}",
                self.path_display,
                String::from_utf8_lossy(&batch.data[n_raw_start..n_raw_end])
            );
        }
        let name_start = n_raw_start + 1;
        let name_end = n_raw_end;

        // Line 2: seq
        let Some((seq_start, seq_end)) = self.read_line_into_vec(&mut batch.data)? else {
            bail!(
                "Missing sequence line from record: {}",
                String::from_utf8_lossy(&batch.data[name_start..name_end])
            );
        };

        // Line 3: +comment
        let Some((c_raw_start, c_raw_end)) = self.read_line_into_vec(&mut batch.data)? else {
            bail!(
                "Missing comment line from record: {}",
                String::from_utf8_lossy(&batch.data[name_start..name_end])
            );
        };
        if c_raw_start == c_raw_end || batch.data[c_raw_start] != b'+' {
            bail!(
                "Invalid FASTQ comment line in {}: {}",
                self.path_display,
                String::from_utf8_lossy(&batch.data[c_raw_start..c_raw_end])
            );
        }
        let comment_start = c_raw_start + 1;
        let comment_end = c_raw_end;

        // Line 4: qual
        let Some((qual_start, qual_end)) = self.read_line_into_vec(&mut batch.data)? else {
            bail!(
                "Missing quality line from record: {}",
                String::from_utf8_lossy(&batch.data[name_start..name_end])
            );
        };

        let seq_len = seq_end - seq_start;
        let qual_len = qual_end - qual_start;
        if seq_len != qual_len {
            let name_s = String::from_utf8_lossy(&batch.data[name_start..name_end]).into_owned();
            batch.data.truncate(base_len);
            bail!(
                "Sequence and quality length don't match for '{name_s}': {seq_len} vs {qual_len}"
            );
        }

        // Guard against u32 overflow on absurdly large batches.
        let _ = u32::try_from(qual_end).context("FASTQ batch exceeds 4 GiB limit")?;

        batch.records.push(RecordMeta {
            name_start: name_start as u32,
            name_end: name_end as u32,
            seq_start: seq_start as u32,
            seq_end: seq_end as u32,
            comment_start: comment_start as u32,
            comment_end: comment_end as u32,
            qual_start: qual_start as u32,
            qual_end: qual_end as u32,
            phred_offset: self.phred_offset,
        });
        Ok(true)
    }

    #[inline]
    fn read_line_into_vec(&mut self, dest: &mut Vec<u8>) -> Result<Option<(usize, usize)>> {
        let start = dest.len();
        loop {
            let buf = self
                .reader
                .fill_buf()
                .with_context(|| format!("Failed reading FASTQ {}", self.path_display))?;
            if buf.is_empty() {
                if dest.len() == start {
                    return Ok(None);
                }
                break;
            }
            if let Some(pos) = memchr(b'\n', buf) {
                dest.extend_from_slice(&buf[..pos]);
                self.reader.consume(pos + 1);
                break;
            }
            let len = buf.len();
            dest.extend_from_slice(buf);
            self.reader.consume(len);
        }
        while dest.len() > start && dest[dest.len() - 1] == b'\r' {
            dest.pop();
        }
        Ok(Some((start, dest.len())))
    }
}

fn push_record_parts(
    batch: &mut FastqBatch,
    name: &[u8],
    seq: &[u8],
    comment: &[u8],
    qual: &[u8],
    phred_offset: i32,
) -> Result<()> {
    let name_start = batch.data.len();
    batch.data.extend_from_slice(name);
    let name_end = batch.data.len();

    let seq_start = batch.data.len();
    batch.data.extend_from_slice(seq);
    let seq_end = batch.data.len();

    let comment_start = batch.data.len();
    batch.data.extend_from_slice(comment);
    let comment_end = batch.data.len();

    let qual_start = batch.data.len();
    batch.data.extend_from_slice(qual);
    let qual_end = batch.data.len();

    let _ = u32::try_from(qual_end).context("FASTQ batch exceeds 4 GiB limit")?;

    batch.records.push(RecordMeta {
        name_start: name_start as u32,
        name_end: name_end as u32,
        seq_start: seq_start as u32,
        seq_end: seq_end as u32,
        comment_start: comment_start as u32,
        comment_end: comment_end as u32,
        qual_start: qual_start as u32,
        qual_end: qual_end as u32,
        phred_offset,
    });
    Ok(())
}

/// Exact port of `PairingValidator.java` and `FastqNamePattern.java`.
pub struct PairingValidator {
    complained_already: bool,
    offset: u64,
    quiet: bool,
}

impl PairingValidator {
    pub fn new(quiet: bool) -> Self {
        Self {
            complained_already: false,
            offset: 0,
            quiet,
        }
    }

    pub fn validate_pair(&mut self, name1: Option<&[u8]>, name2: Option<&[u8]>) -> bool {
        match (name1, name2) {
            (Some(n1), Some(n2)) => {
                if !validate_names(n1, n2) {
                    if !self.complained_already && !self.quiet {
                        self.complained_already = true;
                        eprintln!(
                            "WARNING: Pair validation failed at record: {}",
                            self.offset
                        );
                        eprintln!("         Forward read: {}", String::from_utf8_lossy(n1));
                        eprintln!("         Reverse read: {}", String::from_utf8_lossy(n2));
                    }
                    return false;
                }
            }
            (Some(n1), None) => {
                if !self.complained_already && !self.quiet {
                    self.complained_already = true;
                    eprintln!(
                        "WARNING: Pair validation failed at record: {}",
                        self.offset
                    );
                    eprintln!("         Forward read: {}", String::from_utf8_lossy(n1));
                    eprintln!("         No more reverse reads");
                }
                return false;
            }
            (None, Some(n2)) => {
                if !self.complained_already && !self.quiet {
                    self.complained_already = true;
                    eprintln!(
                        "WARNING: Pair validation failed at record: {}",
                        self.offset
                    );
                    eprintln!("         No more forward reads");
                    eprintln!("         Reverse read: {}", String::from_utf8_lossy(n2));
                }
                return false;
            }
            (None, None) => {}
        }
        self.offset += 1;
        true
    }
}

fn validate_names(name1: &[u8], name2: &[u8]) -> bool {
    if let (Some(c1), Some(c2)) = (canonicalize_name(name1), canonicalize_name(name2)) {
        return c1 == c2;
    }

    let tok1 = name1.split(|&b| b == b' ').next().unwrap_or(name1);
    let tok2 = name2.split(|&b| b == b' ').next().unwrap_or(name2);
    if tok1.len() != tok2.len() {
        return false;
    }
    for (&a, &b) in tok1.iter().zip(tok2.iter()) {
        if a != b && (a != b'1' || b != b'2') {
            return false;
        }
    }
    true
}

/// Canonicalizes CASAVA 1.3 and CASAVA 1.8 Illumina read names without a regex crate.
fn canonicalize_name(name: &[u8]) -> Option<&[u8]> {
    if let Some(m) = match_casava_13(name) {
        return Some(m);
    }
    match_casava_18(name)
}

/// Matches `([^:]+:[0-9]+:[0-9]+:[0-9]+:[0-9]+#[A-Z0-9]+)`
fn match_casava_13(s: &[u8]) -> Option<&[u8]> {
    for tok in s.split(|&b| b == b' ') {
        let mut parts = tok.split(|&b| b == b':');
        let p0 = parts.next()?;
        let p1 = parts.next()?;
        let p2 = parts.next()?;
        let p3 = parts.next()?;
        let p4 = parts.next()?;
        if p0.is_empty()
            || !is_digits(p1)
            || !is_digits(p2)
            || !is_digits(p3)
        {
            continue;
        }
        let hash_pos = match p4.iter().position(|&b| b == b'#') {
            Some(pos) => pos,
            None => continue,
        };
        let y = &p4[..hash_pos];
        let after_hash = &p4[hash_pos + 1..];
        let idx_len = after_hash
            .iter()
            .take_while(|&&b| b.is_ascii_uppercase() || b.is_ascii_digit())
            .count();
        if is_digits(y) && idx_len > 0 {
            let end_offset = (p4.as_ptr() as usize - tok.as_ptr() as usize) + hash_pos + 1 + idx_len;
            return Some(&tok[..end_offset]);
        }
    }
    None
}

/// Matches `([^:]+:[0-9]+:[A-Z0-9]+:[0-9]+:[0-9]+:[0-9]+:[0-9]+)`
fn match_casava_18(s: &[u8]) -> Option<&[u8]> {
    for tok in s.split(|&b| b == b' ') {
        let mut parts = tok.split(|&b| b == b':');
        let (Some(p0), Some(p1), Some(p2), Some(p3), Some(p4), Some(p5), Some(p6)) = (
            parts.next(),
            parts.next(),
            parts.next(),
            parts.next(),
            parts.next(),
            parts.next(),
            parts.next(),
        ) else {
            continue;
        };
        if p0.is_empty()
            || !is_digits(p1)
            || p2.is_empty()
            || !p2
                .iter()
                .all(|&b| b.is_ascii_uppercase() || b.is_ascii_digit())
            || !is_digits(p3)
            || !is_digits(p4)
            || !is_digits(p5)
        {
            continue;
        }
        let y_len = p6.iter().take_while(|&&b| b.is_ascii_digit()).count();
        if y_len > 0 {
            let end_offset = (p6.as_ptr() as usize - tok.as_ptr() as usize) + y_len;
            return Some(&tok[..end_offset]);
        }
    }
    None
}

#[inline]
fn is_digits(b: &[u8]) -> bool {
    !b.is_empty() && b.iter().all(|c| c.is_ascii_digit())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pairing_validator_casava_18_and_fallback() {
        let mut v = PairingValidator::new(true);
        assert!(v.validate_pair(
            Some(b"INST:1:FC123:1:100:200:300 1:N:0:ACGT"),
            Some(b"INST:1:FC123:1:100:200:300 2:N:0:ACGT"),
        ));
        assert!(v.validate_pair(Some(b"READ1/1 desc"), Some(b"READ1/2 desc")));
        assert!(!v.validate_pair(Some(b"READ_A/1"), Some(b"READ_B/2")));
    }
}
