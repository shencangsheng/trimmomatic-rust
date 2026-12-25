use super::{TrimScratch, Trimmer};
use crate::fastq::RecordView;
use anyhow::{bail, Context, Result};

fn apply_single<'a, F>(recs: &mut [Option<RecordView<'a>>], scratch: &mut TrimScratch, mut f: F) -> Result<()>
where
    F: FnMut(RecordView<'a>, &mut Vec<i32>) -> Result<Option<RecordView<'a>>>,
{
    for slot in recs.iter_mut() {
        if let Some(rec) = slot.take() {
            *slot = f(rec, &mut scratch.quals1)?;
        }
    }
    Ok(())
}

/// Exact port of `LeadingTrimmer.java`.
pub struct LeadingTrimmer {
    qual: i32,
}

impl LeadingTrimmer {
    pub fn from_args(args: &str) -> Result<Self> {
        let qual = args
            .parse::<i32>()
            .with_context(|| format!("Invalid LEADING argument: '{args}'"))?;
        Ok(Self { qual })
    }
}

impl Trimmer for LeadingTrimmer {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        scratch: &mut TrimScratch,
    ) -> Result<()> {
        let qual = self.qual;
        apply_single(recs, scratch, |rec, qbuf| {
            rec.quality_as_int(true, qbuf);
            let len = rec.seq.len();
            for i in 0..len {
                if qbuf[i] >= qual {
                    return Ok(Some(rec.subslice(i, len - i)?));
                }
            }
            Ok(None)
        })
    }
}

/// Exact port of `TrailingTrimmer.java`.
/// NOTE (0.36 quirk): loop is `i > 0` (NOT `i >= 0`), so a 1-base read always returns `None`.
pub struct TrailingTrimmer {
    qual: i32,
}

impl TrailingTrimmer {
    pub fn from_args(args: &str) -> Result<Self> {
        let qual = args
            .parse::<i32>()
            .with_context(|| format!("Invalid TRAILING argument: '{args}'"))?;
        Ok(Self { qual })
    }
}

impl Trimmer for TrailingTrimmer {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        scratch: &mut TrimScratch,
    ) -> Result<()> {
        let qual = self.qual;
        apply_single(recs, scratch, |rec, qbuf| {
            rec.quality_as_int(true, qbuf);
            let len = qbuf.len();
            for i in (1..len).rev() {
                if qbuf[i] >= qual {
                    return Ok(Some(rec.subslice(0, i + 1)?));
                }
            }
            Ok(None)
        })
    }
}

/// Exact port of `SlidingWindowTrimmer.java`.
pub struct SlidingWindowTrimmer {
    window_length: usize,
    required_quality: f32,
    total_required_quality: f32,
}

impl SlidingWindowTrimmer {
    pub fn from_args(args: &str) -> Result<Self> {
        let parts: Vec<&str> = args.split(':').collect();
        if parts.len() < 2 {
            bail!("Invalid SLIDINGWINDOW argument: '{args}'");
        }
        let window_length = parts[0]
            .parse::<usize>()
            .with_context(|| format!("Invalid SLIDINGWINDOW window length: '{}'", parts[0]))?;
        let required_quality = parts[1]
            .parse::<f32>()
            .with_context(|| format!("Invalid SLIDINGWINDOW required quality: '{}'", parts[1]))?;
        let total_required_quality = required_quality * window_length as f32;
        Ok(Self {
            window_length,
            required_quality,
            total_required_quality,
        })
    }
}

impl Trimmer for SlidingWindowTrimmer {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        scratch: &mut TrimScratch,
    ) -> Result<()> {
        let win = self.window_length;
        let req = self.required_quality;
        let total_req = self.total_required_quality;
        apply_single(recs, scratch, |rec, qbuf| {
            rec.quality_as_int(true, qbuf);
            let len = qbuf.len();
            if len < win {
                return Ok(None);
            }

            let mut total: i32 = 0;
            for &q in &qbuf[..win] {
                total += q;
            }
            if (total as f32) < total_req {
                return Ok(None);
            }

            let mut length_to_keep = len;
            for i in 0..(len - win) {
                total = total - qbuf[i] + qbuf[i + win];
                if (total as f32) < total_req {
                    length_to_keep = i + win;
                    break;
                }
            }

            let mut i = length_to_keep;
            if i == 0 {
                return Ok(None);
            }
            let mut last_base_q = qbuf[i - 1];
            while (last_base_q as f32) < req && i > 1 {
                i -= 1;
                last_base_q = qbuf[i - 1];
            }

            if i < 1 {
                return Ok(None);
            }
            if i < len {
                Ok(Some(rec.subslice(0, i)?))
            } else {
                Ok(Some(rec))
            }
        })
    }
}

/// Exact port of `MinLenTrimmer.java`.
pub struct MinLenTrimmer {
    min_len: usize,
}

impl MinLenTrimmer {
    pub fn from_args(args: &str) -> Result<Self> {
        let min_len = args
            .parse::<usize>()
            .with_context(|| format!("Invalid MINLEN argument: '{args}'"))?;
        Ok(Self { min_len })
    }
}

impl Trimmer for MinLenTrimmer {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        _scratch: &mut TrimScratch,
    ) -> Result<()> {
        for slot in recs.iter_mut() {
            if let Some(rec) = slot.as_ref() {
                if rec.seq.len() < self.min_len {
                    *slot = None;
                }
            }
        }
        Ok(())
    }
}

/// Exact port of `MaxLenTrimmer.java`.
pub struct MaxLenTrimmer {
    max_len: usize,
}

impl MaxLenTrimmer {
    pub fn from_args(args: &str) -> Result<Self> {
        let max_len = args
            .parse::<usize>()
            .with_context(|| format!("Invalid MAXLEN argument: '{args}'"))?;
        Ok(Self { max_len })
    }
}

impl Trimmer for MaxLenTrimmer {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        _scratch: &mut TrimScratch,
    ) -> Result<()> {
        for slot in recs.iter_mut() {
            if let Some(rec) = slot.as_ref() {
                if rec.seq.len() > self.max_len {
                    *slot = None;
                }
            }
        }
        Ok(())
    }
}

/// Exact port of `CropTrimmer.java`.
pub struct CropTrimmer {
    len: usize,
}

impl CropTrimmer {
    pub fn from_args(args: &str) -> Result<Self> {
        let len = args
            .parse::<usize>()
            .with_context(|| format!("Invalid CROP argument: '{args}'"))?;
        Ok(Self { len })
    }
}

impl Trimmer for CropTrimmer {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        scratch: &mut TrimScratch,
    ) -> Result<()> {
        let target = self.len;
        apply_single(recs, scratch, |rec, _| {
            if rec.seq.len() < target {
                Ok(Some(rec))
            } else {
                Ok(Some(rec.subslice(0, target)?))
            }
        })
    }
}

struct CropSpec {
    first_bases: i32,
    mid_bases: i32,
    last_bases: i32,
    first_max_length: i32,
    mid_max_length: i32,
    last_max_length: i32,
}

impl CropSpec {
    fn parse(args: &str, name: &str) -> Result<Self> {
        let default_max = i32::MAX / 2;
        let parts: Vec<&str> = args.split(':').collect();
        let parse_i = |idx: usize| -> Result<i32> {
            parts[idx]
                .parse::<i32>()
                .with_context(|| format!("Invalid {name} argument: '{}'", parts[idx]))
        };
        let (mut fb, mut mb, mut lb) = (0, 0, 0);
        let (mut fm, mut mm, mut lm) = (default_max, default_max, default_max);
        match parts.len() {
            1 => {
                fb = parse_i(0)?;
                mb = fb;
                lb = fb;
            }
            2 => {
                fb = parse_i(0)?;
                mb = fb;
                lb = fb;
                fm = parse_i(1)?;
                mm = fm;
                lm = fm;
            }
            4 => {
                fb = parse_i(0)?;
                mb = fb;
                fm = parse_i(1)?;
                mm = fm;
                lb = parse_i(2)?;
                lm = parse_i(3)?;
            }
            6 => {
                fb = parse_i(0)?;
                fm = parse_i(1)?;
                mb = parse_i(2)?;
                mm = parse_i(3)?;
                lb = parse_i(4)?;
                lm = parse_i(5)?;
            }
            _ => {}
        }
        Ok(Self {
            first_bases: fb,
            mid_bases: mb,
            last_bases: lb,
            first_max_length: fm,
            mid_max_length: mm,
            last_max_length: lm,
        })
    }

    #[inline]
    fn params_for(&self, idx: usize, last_idx: usize) -> (i32, i32) {
        if idx == 0 {
            (self.first_bases, self.first_max_length)
        } else if idx == last_idx {
            (self.last_bases, self.last_max_length)
        } else {
            (self.mid_bases, self.mid_max_length)
        }
    }
}

/// Exact port of `HeadCropTrimmer.java`.
pub struct HeadCropTrimmer {
    spec: CropSpec,
}

impl HeadCropTrimmer {
    pub fn from_args(args: &str) -> Result<Self> {
        Ok(Self {
            spec: CropSpec::parse(args, "HEADCROP")?,
        })
    }
}

impl Trimmer for HeadCropTrimmer {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        _scratch: &mut TrimScratch,
    ) -> Result<()> {
        if recs.is_empty() {
            return Ok(());
        }
        let last = recs.len() - 1;
        for (idx, slot) in recs.iter_mut().enumerate() {
            if let Some(rec) = slot.take() {
                let (bases, max_len) = self.spec.params_for(idx, last);
                let len = rec.seq.len() as i32;
                let mut to_trim = bases;
                let over_len = len - to_trim - max_len;
                if over_len > 0 {
                    to_trim += over_len;
                }
                if len <= to_trim {
                    *slot = None;
                } else if to_trim == 0 {
                    *slot = Some(rec);
                } else {
                    *slot = Some(rec.subslice(to_trim as usize, (len - to_trim) as usize)?);
                }
            }
        }
        Ok(())
    }
}

/// Exact port of `TailCropTrimmer.java`.
pub struct TailCropTrimmer {
    spec: CropSpec,
}

impl TailCropTrimmer {
    pub fn from_args(args: &str) -> Result<Self> {
        Ok(Self {
            spec: CropSpec::parse(args, "TAILCROP")?,
        })
    }
}

impl Trimmer for TailCropTrimmer {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        _scratch: &mut TrimScratch,
    ) -> Result<()> {
        if recs.is_empty() {
            return Ok(());
        }
        let last = recs.len() - 1;
        for (idx, slot) in recs.iter_mut().enumerate() {
            if let Some(rec) = slot.take() {
                let (bases, max_len) = self.spec.params_for(idx, last);
                let len = rec.seq.len() as i32;
                let mut to_trim = bases;
                let over_len = len - to_trim - max_len;
                if over_len > 0 {
                    to_trim += over_len;
                }
                if len <= to_trim {
                    *slot = None;
                } else if to_trim == 0 {
                    *slot = Some(rec);
                } else {
                    *slot = Some(rec.subslice(0, (len - to_trim) as usize)?);
                }
            }
        }
        Ok(())
    }
}

/// Exact port of `AvgQualTrimmer.java`.
pub struct AvgQualTrimmer {
    qual: i32,
}

impl AvgQualTrimmer {
    pub fn from_args(args: &str) -> Result<Self> {
        let qual = args
            .parse::<i32>()
            .with_context(|| format!("Invalid AVGQUAL argument: '{args}'"))?;
        Ok(Self { qual })
    }
}

impl Trimmer for AvgQualTrimmer {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        scratch: &mut TrimScratch,
    ) -> Result<()> {
        let qual = self.qual;
        apply_single(recs, scratch, |rec, qbuf| {
            rec.quality_as_int(true, qbuf);
            let total: i32 = qbuf.iter().sum();
            if total < qual * (rec.seq.len() as i32) {
                Ok(None)
            } else {
                Ok(Some(rec))
            }
        })
    }
}

/// Exact port of `BaseCountTrimmer.java`.
pub struct BaseCountTrimmer {
    base_set: [bool; 256],
    min_count: i32,
    max_count: Option<i32>,
}

impl BaseCountTrimmer {
    pub fn from_args(args: &str) -> Result<Self> {
        let parts: Vec<&str> = args.split(':').collect();
        let mut base_set = [false; 256];
        for &b in parts[0].as_bytes() {
            base_set[b as usize] = true;
        }
        let min_count = if parts.len() > 1 {
            parts[1]
                .parse::<i32>()
                .with_context(|| format!("Invalid BASECOUNT minCount: '{}'", parts[1]))?
        } else {
            0
        };
        let max_count = if parts.len() > 2 {
            Some(
                parts[2]
                    .parse::<i32>()
                    .with_context(|| format!("Invalid BASECOUNT maxCount: '{}'", parts[2]))?,
            )
        } else {
            None
        };
        Ok(Self {
            base_set,
            min_count,
            max_count,
        })
    }
}

impl Trimmer for BaseCountTrimmer {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        _scratch: &mut TrimScratch,
    ) -> Result<()> {
        for slot in recs.iter_mut() {
            if let Some(rec) = slot.as_ref() {
                let mut count = 0i32;
                for &b in rec.seq {
                    if self.base_set[b as usize] {
                        count += 1;
                    }
                }
                if count < self.min_count {
                    *slot = None;
                } else if let Some(max) = self.max_count {
                    if count > max {
                        *slot = None;
                    }
                }
            }
        }
        Ok(())
    }
}

/// Exact port of `MaximumInformationTrimmer.java`.
pub struct MaxInfoTrimmer {
    length_score: Vec<i64>,
    qual_prob: Vec<i64>,
}

impl MaxInfoTrimmer {
    const LONGEST_READ: usize = 1000;
    const MAXQUAL: usize = 60;

    fn calc_normalization(arr: &[f64], margin: i32) -> f64 {
        let mut max_val = arr[0];
        for &v in &arr[1..] {
            let av = v.abs();
            if av > max_val {
                max_val = av;
            }
        }
        (i64::MAX as f64) / (max_val * margin as f64)
    }

    pub fn from_args(args: &str) -> Result<Self> {
        let parts: Vec<&str> = args.split(':').collect();
        if parts.len() < 2 {
            bail!("Invalid MAXINFO argument: '{args}'");
        }
        let par_length = parts[0]
            .parse::<i32>()
            .with_context(|| format!("Invalid MAXINFO targetLength: '{}'", parts[0]))?;
        let strictness = parts[1]
            .parse::<f32>()
            .with_context(|| format!("Invalid MAXINFO strictness: '{}'", parts[1]))?;
        let strict_d = strictness as f64;

        let mut length_tmp = Vec::with_capacity(Self::LONGEST_READ);
        for i in 0..Self::LONGEST_READ {
            let pow1 = ((par_length - i as i32 - 1) as f64).exp();
            let unique = (1.0 / (1.0 + pow1)).ln();
            let coverage = ((i + 1) as f64).ln() * (1.0 - strict_d);
            length_tmp.push(unique + coverage);
        }

        let mut qual_tmp = Vec::with_capacity(Self::MAXQUAL + 1);
        for i in 0..=Self::MAXQUAL {
            qual_tmp.push((1.0 - (0.1_f64).powf((0.5 + i as f64) / 10.0)).ln() * strict_d);
        }

        let margin = (Self::LONGEST_READ * 2) as i32;
        let norm_ratio = Self::calc_normalization(&length_tmp, margin)
            .max(Self::calc_normalization(&qual_tmp, margin));

        let length_score = length_tmp.iter().map(|&v| (v * norm_ratio) as i64).collect();
        let qual_prob = qual_tmp.iter().map(|&v| (v * norm_ratio) as i64).collect();

        Ok(Self {
            length_score,
            qual_prob,
        })
    }
}

impl Trimmer for MaxInfoTrimmer {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        scratch: &mut TrimScratch,
    ) -> Result<()> {
        apply_single(recs, scratch, |rec, qbuf| {
            rec.quality_as_int(true, qbuf);
            let mut accum_quality: i64 = 0;
            let mut max_score: f64 = -f64::MAX;
            let mut max_score_pos: usize = 0;
            let len = qbuf.len();

            if len > self.length_score.len() {
                bail!("MAXINFO read length {len} exceeds LONGEST_READ ({})", self.length_score.len());
            }

            for (i, &raw_q) in qbuf.iter().enumerate() {
                let q = raw_q.clamp(0, Self::MAXQUAL as i32) as usize;
                accum_quality = accum_quality.wrapping_add(self.qual_prob[q]);
                let score = self.length_score[i].wrapping_add(accum_quality);
                let score_f = score as f64;
                if score_f >= max_score {
                    max_score = score_f;
                    max_score_pos = i + 1;
                }
            }

            if max_score_pos < 1 || max_score == 0.0 {
                return Ok(None);
            }
            if max_score_pos < len {
                Ok(Some(rec.subslice(0, max_score_pos)?))
            } else {
                Ok(Some(rec))
            }
        })
    }
}

/// Exact port of `ToPhred33Trimmer.java`.
pub struct ToPhred33Trimmer;

impl Trimmer for ToPhred33Trimmer {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        _scratch: &mut TrimScratch,
    ) -> Result<()> {
        for slot in recs.iter_mut() {
            if let Some(rec) = slot.as_mut() {
                if rec.phred_offset != 33 {
                    let transformed: Vec<u8> = rec
                        .qual_bytes()
                        .iter()
                        .map(|&q| q.wrapping_sub(31))
                        .collect();
                    rec.owned_qual = Some(transformed);
                    rec.phred_offset = 33;
                }
            }
        }
        Ok(())
    }
}

/// Exact port of `ToPhred64Trimmer.java`.
pub struct ToPhred64Trimmer;

impl Trimmer for ToPhred64Trimmer {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        _scratch: &mut TrimScratch,
    ) -> Result<()> {
        for slot in recs.iter_mut() {
            if let Some(rec) = slot.as_mut() {
                if rec.phred_offset != 64 {
                    let transformed: Vec<u8> = rec
                        .qual_bytes()
                        .iter()
                        .map(|&q| q.wrapping_add(31))
                        .collect();
                    rec.owned_qual = Some(transformed);
                    rec.phred_offset = 64;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mk(seq: &'static [u8], qual: &'static [u8]) -> RecordView<'static> {
        RecordView {
            name: b"r1",
            seq,
            comment: b"",
            qual,
            head_pos: 0,
            phred_offset: 33,
            owned_qual: None,
        }
    }

    #[test]
    fn trailing_one_base_read_dropped_like_036() {
        let t = TrailingTrimmer::from_args("3").expect("trailing");
        let mut recs = [Some(mk(b"A", b"I"))];
        let mut sc = TrimScratch::default();
        t.process_records(&mut recs, &mut sc).expect("process");
        // Trimmomatic 0.36 loops `for (i = len-1; i > 0; i--)`, dropping 1-base reads.
        assert!(recs[0].is_none());
    }

    #[test]
    fn n_base_treated_as_zero_quality() {
        let t = LeadingTrimmer::from_args("3").expect("leading");
        let mut recs = [Some(mk(b"NACGT", b"IIIII"))];
        let mut sc = TrimScratch::default();
        t.process_records(&mut recs, &mut sc).expect("process");
        let out = recs[0].as_ref().expect("kept");
        assert_eq!(out.seq, b"ACGT");
        assert_eq!(out.head_pos, 1);
    }

    #[test]
    fn sliding_window_matches_036() {
        let t = SlidingWindowTrimmer::from_args("4:20").expect("sw");
        // First 4 bases qual 30 (sum 120 >= 80), then 4 low qual bases (ASCII '!' = 0).
        let mut recs = [Some(mk(b"ACGTACGT", b"????!!!!"))];
        let mut sc = TrimScratch::default();
        t.process_records(&mut recs, &mut sc).expect("process");
        let out = recs[0].as_ref().expect("kept");
        assert_eq!(out.seq, b"ACGT");
    }

    #[test]
    fn crop_and_minlen() {
        let c = CropTrimmer::from_args("4").expect("crop");
        let m = MinLenTrimmer::from_args("5").expect("minlen");
        let mut recs = [Some(mk(b"ACGTACGT", b"IIIIIIII"))];
        let mut sc = TrimScratch::default();
        c.process_records(&mut recs, &mut sc).expect("crop run");
        assert_eq!(recs[0].as_ref().expect("kept").seq, b"ACGT");
        m.process_records(&mut recs, &mut sc).expect("minlen run");
        assert!(recs[0].is_none());
    }
}
