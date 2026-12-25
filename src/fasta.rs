use anyhow::{bail, Context, Result};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

#[derive(Debug, Clone)]
pub struct FastaRecord {
    pub name: String,
    pub sequence: Vec<u8>,
}

/// Parses a FASTA file matching Trimmomatic 0.36 `FastaParser.java`:
/// - skips lines until one starting with `>`
/// - trims text after `>`, splits on `|` or ` `, takes first token as `name`
/// - skips lines starting with `;`
/// - concatenates trimmed sequence lines
pub fn parse_fasta(path: &Path) -> Result<Vec<FastaRecord>> {
    let file =
        File::open(path).with_context(|| format!("Failed to open FASTA file {}", path.display()))?;
    let mut reader = BufReader::with_capacity(1024 * 1024, file);
    let mut records = Vec::new();
    let mut line = String::new();
    let mut current_line: Option<String> = None;

    loop {
        let header_line = match current_line.take() {
            Some(l) => l,
            None => {
                line.clear();
                let n = reader.read_line(&mut line).with_context(|| {
                    format!("Failed to read from FASTA file {}", path.display())
                })?;
                if n == 0 {
                    break;
                }
                strip_eol(&line).to_string()
            }
        };

        if !header_line.starts_with('>') {
            continue;
        }

        let full_name = header_line[1..].trim();
        let name = full_name
            .split(|c| c == '|' || c == ' ')
            .next()
            .unwrap_or("")
            .to_string();

        let mut seq = String::new();
        loop {
            line.clear();
            let n = reader.read_line(&mut line).with_context(|| {
                format!("Failed to read sequence from FASTA file {}", path.display())
            })?;
            if n == 0 {
                current_line = None;
                break;
            }
            let s = strip_eol(&line);
            if s.starts_with('>') {
                current_line = Some(s.to_string());
                break;
            }
            if !s.starts_with(';') {
                seq.push_str(s.trim());
            }
        }

        let trimmed_seq = seq.trim();
        if trimmed_seq.is_empty() && name.is_empty() {
            bail!("Invalid empty FASTA record in {}", path.display());
        }
        records.push(FastaRecord {
            name,
            sequence: trimmed_seq.as_bytes().to_vec(),
        });
    }

    Ok(records)
}

#[inline]
fn strip_eol(s: &str) -> &str {
    s.trim_end_matches(['\r', '\n'])
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn tmp_file(name: &str, content: &str) -> std::path::PathBuf {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0);
        let path = std::env::temp_dir().join(format!("tm_rust_{name}_{nanos}.fa"));
        let mut f = File::create(&path).expect("create temp fasta");
        f.write_all(content.as_bytes()).expect("write temp fasta");
        path
    }

    #[test]
    fn parse_fasta_handles_comments_and_delimiters() {
        let p = tmp_file(
            "fasta_test",
            ">PrefixPE-1/1|extra info\n;ignored comment\nACGT\nTGCA\n>Seq2 some desc\nAAAA\n",
        );
        let recs = parse_fasta(&p).expect("parse fasta");
        let _ = std::fs::remove_file(&p);
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].name, "PrefixPE-1/1");
        assert_eq!(recs[0].sequence, b"ACGTTGCA");
        assert_eq!(recs[1].name, "Seq2");
        assert_eq!(recs[1].sequence, b"AAAA");
    }
}
