use super::{TrimScratch, Trimmer};
use crate::fasta::parse_fasta;
use crate::fastq::RecordView;
use anyhow::{bail, Context, Result};
use std::collections::{HashMap, HashSet};
use std::path::Path;

const PREFIX: &str = "Prefix";
const SUFFIX_F: &str = "/1";
const SUFFIX_R: &str = "/2";
const INTERLEAVE: usize = 4;
const LOG10_4: f32 = 0.60206_f32;

const BASE_A: u64 = 0x1;
const BASE_C: u64 = 0x4;
const BASE_G: u64 = 0x8;
const BASE_T: u64 = 0x2;

#[inline]
fn pack_ch(ch: u8, rev: bool) -> u64 {
    if !rev {
        match ch {
            b'A' => BASE_A,
            b'C' => BASE_C,
            b'G' => BASE_G,
            b'T' => BASE_T,
            _ => 0,
        }
    } else {
        match ch {
            b'A' => BASE_T,
            b'C' => BASE_G,
            b'G' => BASE_C,
            b'T' => BASE_A,
            _ => 0,
        }
    }
}

#[inline]
fn comp_ch(ch: u8) -> u8 {
    match ch {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

#[inline]
fn calc_single_mask(length: usize) -> u64 {
    if length < 16 {
        (!0u64) << ((16 - length) * 4)
    } else {
        !0u64
    }
}

#[inline]
fn pack_seq_external_into(seq: &[u8], out: &mut Vec<u64>) {
    out.clear();
    out.reserve(seq.len());
    let mut pack: u64 = 0;
    let mut offset: usize = 0;
    for _ in 0..15 {
        let tmp = if offset < seq.len() {
            pack_ch(seq[offset], false)
        } else {
            0
        };
        pack = (pack << 4) | tmp;
        offset += 1;
    }
    for _ in 0..seq.len() {
        let tmp = if offset < seq.len() {
            pack_ch(seq[offset], false)
        } else {
            0
        };
        pack = (pack << 4) | tmp;
        out.push(pack);
        offset += 1;
    }
}

#[inline]
fn pack_seq_internal_into(seq: &[u8], reverse: bool, out: &mut Vec<u64>) {
    out.clear();
    if seq.len() < 16 {
        return;
    }
    out.reserve(seq.len() - 15);
    let mut pack: u64 = 0;
    if !reverse {
        for (i, &b) in seq.iter().enumerate() {
            let tmp = pack_ch(b, false);
            pack = (pack << 4) | tmp;
            if i >= 15 {
                out.push(pack);
            }
        }
    } else {
        for (i, &b) in seq.iter().enumerate() {
            let tmp = pack_ch(b, true);
            pack = (pack >> 4) | (tmp << 60);
            if i >= 15 {
                out.push(pack);
            }
        }
    }
}

struct PrefixPair {
    prefix1: Vec<u8>,
    prefix2: Vec<u8>,
}

impl PrefixPair {
    fn new(mut prefix1: Vec<u8>, mut prefix2: Vec<u8>, quiet: bool) -> Self {
        if !quiet {
            eprintln!(
                "Using PrefixPair: '{}' and '{}'",
                String::from_utf8_lossy(&prefix1),
                String::from_utf8_lossy(&prefix2)
            );
        }
        let len1 = prefix1.len();
        let len2 = prefix2.len();
        if len1 != len2 {
            let min_len = len1.min(len2);
            prefix1 = prefix1[len1 - min_len..].to_vec();
            prefix2 = prefix2[len2 - min_len..].to_vec();
        }
        Self { prefix1, prefix2 }
    }

    fn palindrome_reads_compare(
        &self,
        rec1: &RecordView<'_>,
        rec2: &RecordView<'_>,
        seed_max: u32,
        min_palindrome_likelihood: f32,
        min_prefix: i32,
        scratch: &mut TrimScratch,
    ) -> Option<i32> {
        let prefix_len = self.prefix1.len();
        let seqlen1 = rec1.seq.len() + prefix_len;
        let seqlen2 = rec2.seq.len() + prefix_len;
        if seqlen1 < 15 || seqlen2 < 15 {
            return None;
        }

        scratch.pack_tmp.clear();
        scratch.pack_tmp.extend_from_slice(&self.prefix1);
        scratch.pack_tmp.extend_from_slice(rec1.seq);
        pack_seq_internal_into(&scratch.pack_tmp, false, &mut scratch.pack_rec1);

        scratch.pack_tmp.clear();
        scratch.pack_tmp.extend_from_slice(&self.prefix2);
        scratch.pack_tmp.extend_from_slice(rec2.seq);
        pack_seq_internal_into(&scratch.pack_tmp, true, &mut scratch.pack_rec2);

        let pack1 = &scratch.pack_rec1;
        let pack2 = &scratch.pack_rec2;

        let mut test_index: usize = 0;
        let mut ref_index: usize = prefix_len;

        if pack1.len() <= ref_index || pack2.len() <= ref_index {
            return None;
        }

        let mut count: i32 = 0;
        let seed_skip = prefix_len as i32 - 16;
        if seed_skip > 0 {
            test_index = seed_skip as usize;
            count = seed_skip;
        }

        let max_count = seqlen1.max(seqlen2) as i32 - 15 - min_prefix;

        while count < max_count {
            let ref1 = pack1[ref_index];
            let ref2 = pack2[ref_index];

            let match1 = test_index < pack2.length_or_len()
                && (ref1 ^ pack2[test_index]).count_ones() <= seed_max;
            let match2 = test_index < pack1.length_or_len()
                && (ref2 ^ pack1[test_index]).count_ones() <= seed_max;

            if match1 || match2 {
                let total_overlap = (count + prefix_len as i32 + 16) as usize;
                let skip2 = total_overlap.saturating_sub(seqlen1);
                let skip1 = total_overlap.saturating_sub(seqlen2);
                let actual_overlap = total_overlap.saturating_sub(skip1).saturating_sub(skip2);

                let pal_likelihood = self.calculate_palindrome_difference_quality(
                    rec1,
                    rec2,
                    actual_overlap,
                    skip1,
                    skip2,
                    &mut scratch.quals1,
                    &mut scratch.quals2,
                    &mut scratch.likelihood,
                );

                if pal_likelihood >= min_palindrome_likelihood {
                    return Some(total_overlap as i32 - (prefix_len as i32) * 2);
                }
            }

            count += 1;
            let test_ref_index = ref_index + 1;
            if (count & 0x1) == 0 && test_ref_index < pack1.len() && test_ref_index < pack2.len() {
                ref_index += 1;
            } else {
                test_index += 1;
            }
        }

        None
    }

    #[allow(clippy::too_many_arguments)]
    fn calculate_palindrome_difference_quality(
        &self,
        rec1: &RecordView<'_>,
        rec2: &RecordView<'_>,
        overlap: usize,
        skip1: usize,
        skip2: usize,
        quals1: &mut Vec<i32>,
        quals2: &mut Vec<i32>,
        likelihood: &mut Vec<f32>,
    ) -> f32 {
        rec1.quality_as_int(true, quals1);
        rec2.quality_as_int(true, quals2);

        let prefix_len = self.prefix1.len();
        likelihood.clear();
        likelihood.reserve(overlap);

        for i in 0..overlap {
            let offset1 = i + skip1;
            let offset2 = skip2 + overlap - i - 1;

            let ch1 = if offset1 < prefix_len {
                self.prefix1[offset1]
            } else {
                rec1.seq[offset1 - prefix_len]
            };
            let raw_ch2 = if offset2 < prefix_len {
                self.prefix2[offset2]
            } else {
                rec2.seq[offset2 - prefix_len]
            };
            let ch2 = comp_ch(raw_ch2);

            let qual1 = if offset1 < prefix_len {
                100
            } else {
                quals1[offset1 - prefix_len]
            };
            let qual2 = if offset2 < prefix_len {
                100
            } else {
                quals2[offset2 - prefix_len]
            };

            let val = if ch1 == b'N' || ch2 == b'N' {
                0.0_f32
            } else if ch1 != ch2 {
                // CRITICAL Trimmomatic 0.36 parity:
                // Java writes `-qual1 / 10` (integer division!) before widening to float.
                if qual1 < qual2 {
                    ((-qual1) / 10) as f32
                } else {
                    ((-qual2) / 10) as f32
                }
            } else {
                LOG10_4
            };
            likelihood.push(val);
        }

        let mut total = 0.0_f32;
        for &v in likelihood.iter() {
            total += v;
        }
        total
    }
}

trait SliceLen {
    fn length_or_len(&self) -> usize;
}
impl SliceLen for Vec<u64> {
    #[inline]
    fn length_or_len(&self) -> usize {
        self.len()
    }
}

enum ClipKind {
    Short { mask: u64 },
    Medium,
    Long,
}

struct ClippingSeq {
    seq: Vec<u8>,
    pack: Vec<u64>,
    kind: ClipKind,
}

impl ClippingSeq {
    fn new(seq: Vec<u8>, quiet: bool) -> Self {
        if seq.len() < 16 {
            if !quiet {
                eprintln!(
                    "Using Short Clipping Sequence: '{}'",
                    String::from_utf8_lossy(&seq)
                );
            }
            let mask = calc_single_mask(seq.len());
            let mut pack = Vec::new();
            pack_seq_external_into(&seq, &mut pack);
            Self {
                seq,
                pack,
                kind: ClipKind::Short { mask },
            }
        } else if seq.len() < 24 {
            if !quiet {
                eprintln!(
                    "Using Medium Clipping Sequence: '{}'",
                    String::from_utf8_lossy(&seq)
                );
            }
            let mut pack = Vec::new();
            pack_seq_internal_into(&seq, false, &mut pack);
            Self {
                seq,
                pack,
                kind: ClipKind::Medium,
            }
        } else {
            if !quiet {
                eprintln!(
                    "Using Long Clipping Sequence: '{}'",
                    String::from_utf8_lossy(&seq)
                );
            }
            let mut full_pack = Vec::new();
            pack_seq_internal_into(&seq, false, &mut full_pack);
            let mut pack = Vec::with_capacity((full_pack.len() + INTERLEAVE - 1) / INTERLEAVE);
            for i in (0..full_pack.len()).step_by(INTERLEAVE) {
                pack.push(full_pack[i]);
            }
            Self {
                seq,
                pack,
                kind: ClipKind::Long,
            }
        }
    }

    fn reads_seq_compare(
        &self,
        rec: &RecordView<'_>,
        pack_rec: &[u64],
        seed_max: u32,
        min_sequence_overlap: i32,
        min_sequence_likelihood: f32,
        quals: &mut Vec<i32>,
        offsets: &mut Vec<i32>,
        likelihood: &mut Vec<f32>,
        merges: &mut Vec<f32>,
    ) -> Option<i32> {
        offsets.clear();
        let pack_rec_max = pack_rec.len() as i32 - min_sequence_overlap;
        if pack_rec_max <= 0 {
            return None;
        }

        match self.kind {
            ClipKind::Short { mask } => {
                let pack_clip_max = self.pack.len() as i32 - min_sequence_overlap;
                if pack_clip_max <= 0 {
                    return None;
                }
                for i in 0..pack_rec_max as usize {
                    let combo_mask = calc_single_mask(pack_rec.len() - i) & mask;
                    let pr = pack_rec[i];
                    for j in 0..pack_clip_max as usize {
                        if ((pr ^ self.pack[j]) & combo_mask).count_ones() <= seed_max {
                            offsets.push(i as i32 - j as i32);
                        }
                    }
                }
            }
            ClipKind::Medium => {
                for i in 0..pack_rec_max as usize {
                    let combo_mask = calc_single_mask(pack_rec.len() - i);
                    let pr = pack_rec[i];
                    for (j, &pc) in self.pack.iter().enumerate() {
                        if ((pr ^ pc) & combo_mask).count_ones() <= seed_max {
                            offsets.push(i as i32 - j as i32);
                        }
                    }
                }
            }
            ClipKind::Long => {
                for i in 0..pack_rec_max as usize {
                    let combo_mask = calc_single_mask(pack_rec.len() - i);
                    let pr = pack_rec[i];
                    for (j, &pc) in self.pack.iter().enumerate() {
                        if ((pr ^ pc) & combo_mask).count_ones() <= seed_max {
                            offsets.push(i as i32 - (j * INTERLEAVE) as i32);
                        }
                    }
                }
            }
        }

        if offsets.is_empty() {
            return None;
        }

        // Match Java `TreeSet<Integer>` iteration order (ascending, unique).
        offsets.sort_unstable();
        offsets.dedup();

        let rec_len = rec.seq.len() as i32;
        let clip_len = self.seq.len() as i32;

        for &offset in offsets.iter() {
            let rec_comp_len = if offset > 0 { rec_len - offset } else { rec_len };
            let clip_comp_len = if offset < 0 {
                clip_len + offset
            } else {
                clip_len
            };
            let comp_len = rec_comp_len.min(clip_comp_len);
            if comp_len > min_sequence_overlap {
                let seq_likelihood = calculate_difference_quality(
                    rec.seq,
                    quals,
                    &self.seq,
                    comp_len as usize,
                    offset,
                    likelihood,
                    merges,
                );
                if seq_likelihood >= min_sequence_likelihood {
                    return Some(offset);
                }
            }
        }

        None
    }
}

#[inline]
fn calculate_difference_quality(
    rec_seq: &[u8],
    quals: &[i32],
    clip_seq: &[u8],
    overlap: usize,
    rec_offset: i32,
    likelihood: &mut Vec<f32>,
    merges: &mut Vec<f32>,
) -> f32 {
    let mut rec_pos = if rec_offset > 0 {
        rec_offset as usize
    } else {
        0
    };
    let mut clip_pos = if rec_offset < 0 {
        (-rec_offset) as usize
    } else {
        0
    };

    likelihood.clear();
    likelihood.reserve(overlap);

    for _ in 0..overlap {
        let ch1 = rec_seq[rec_pos];
        let ch2 = clip_seq[clip_pos];
        let val = if ch1 == b'N' || ch2 == b'N' {
            0.0_f32
        } else if ch1 != ch2 {
            // Note: sequence clipping uses float division `-quals[recPos] / 10.0f`
            (-(quals[rec_pos] as f32)) / 10.0_f32
        } else {
            LOG10_4
        };
        likelihood.push(val);
        rec_pos += 1;
        clip_pos += 1;
    }

    calculate_maximum_range(likelihood, merges)
}

/// Exact port of Trimmomatic 0.36 `IlluminaClippingSeq.calculateMaximumRange(float[] vals)`.
///
/// CRITICAL 0.36 parity note:
/// In upstream Trimmomatic 0.36 `IlluminaClippingTrimmer.java`, the `ListIterator` merge loop
/// calls `prev = mergeIter.previous()` immediately after `val = mergeIter.next()`, which returns
/// `val` itself (always `< 0`) instead of the preceding element. Therefore `prev > -val` is always
/// false, so negative dips are never merged across runs and the function effectively returns the
/// maximum positive contiguous run sum (or `0.0`).
fn calculate_maximum_range(vals: &[f32], merges: &mut Vec<f32>) -> f32 {
    merges.clear();
    let mut total = 0.0_f32;
    for &val in vals {
        if (total > 0.0 && val < 0.0) || (total < 0.0 && val > 0.0) {
            merges.push(total);
            total = val;
        } else {
            total += val;
        }
    }
    merges.push(total);

    let mut max = 0.0_f32;
    for &val in merges.iter() {
        if val > max {
            max = val;
        }
    }
    max
}

#[inline]
fn min_opt(a: Option<i32>, b: Option<i32>) -> Option<i32> {
    match (a, b) {
        (None, x) | (x, None) => x,
        (Some(x), Some(y)) => Some(x.min(y)),
    }
}

/// Exact port of `IlluminaClippingTrimmer.java`.
pub struct IlluminaClippingTrimmer {
    seed_max: u32,
    min_palindrome_likelihood: f32,
    min_sequence_likelihood: f32,
    min_sequence_overlap: i32,
    min_prefix: i32,
    palindrome_keep_both: bool,
    prefix_pairs: Vec<PrefixPair>,
    forward_seqs: Vec<ClippingSeq>,
    reverse_seqs: Vec<ClippingSeq>,
    common_seqs: Vec<ClippingSeq>,
}

impl IlluminaClippingTrimmer {
    pub fn from_args(args: &str, quiet: bool) -> Result<Self> {
        let parts: Vec<&str> = args.split(':').collect();
        if parts.len() < 4 {
            bail!("Invalid ILLUMINACLIP argument (expected at least 4 colon-separated fields): '{args}'");
        }
        let seq_path = Path::new(parts[0]);
        let seed_max_miss = parts[1]
            .parse::<i32>()
            .with_context(|| format!("Invalid ILLUMINACLIP seedMismatches: '{}'", parts[1]))?;
        let min_palindrome_likelihood = parts[2]
            .parse::<i32>()
            .with_context(|| format!("Invalid ILLUMINACLIP palindromeClipThreshold: '{}'", parts[2]))?;
        let min_sequence_likelihood = parts[3]
            .parse::<i32>()
            .with_context(|| format!("Invalid ILLUMINACLIP simpleClipThreshold: '{}'", parts[3]))?;

        let min_prefix = if parts.len() > 4 {
            parts[4]
                .parse::<i32>()
                .with_context(|| format!("Invalid ILLUMINACLIP minAdapterLength: '{}'", parts[4]))?
        } else {
            8
        };
        let palindrome_keep_both = if parts.len() > 5 {
            parts[5].eq_ignore_ascii_case("true")
        } else {
            false
        };

        let mut min_sequence_overlap = (min_sequence_likelihood as f32 / LOG10_4) as i32;
        if min_sequence_overlap > 15 {
            min_sequence_overlap = 15;
        }

        let records = parse_fasta(seq_path)?;
        let mut forward_map: HashMap<String, Vec<u8>> = HashMap::new();
        let mut reverse_map: HashMap<String, Vec<u8>> = HashMap::new();
        let mut common_map: HashMap<String, Vec<u8>> = HashMap::new();
        let mut forward_prefix: HashSet<String> = HashSet::new();
        let mut reverse_prefix: HashSet<String> = HashSet::new();

        for rec in records {
            if rec.name.ends_with(SUFFIX_F) {
                if rec.name.starts_with(PREFIX) {
                    let clipped = &rec.name[..rec.name.len() - SUFFIX_F.len()];
                    forward_prefix.insert(clipped.to_string());
                }
                forward_map.insert(rec.name, rec.sequence);
            } else if rec.name.ends_with(SUFFIX_R) {
                if rec.name.starts_with(PREFIX) {
                    let clipped = &rec.name[..rec.name.len() - SUFFIX_R.len()];
                    reverse_prefix.insert(clipped.to_string());
                }
                reverse_map.insert(rec.name, rec.sequence);
            } else {
                common_map.insert(rec.name, rec.sequence);
            }
        }

        // Sort prefix names deterministically for consistent log output.
        let mut prefix_names: Vec<String> = forward_prefix
            .intersection(&reverse_prefix)
            .cloned()
            .collect();
        prefix_names.sort();

        let mut prefix_pairs = Vec::new();
        for pfx in prefix_names {
            let f_name = format!("{pfx}{SUFFIX_F}");
            let r_name = format!("{pfx}{SUFFIX_R}");
            if let (Some(f_seq), Some(r_seq)) = (forward_map.remove(&f_name), reverse_map.remove(&r_name)) {
                prefix_pairs.push(PrefixPair::new(f_seq, r_seq, quiet));
            }
        }

        let forward_seqs = map_clipping_set(forward_map, quiet);
        let reverse_seqs = map_clipping_set(reverse_map, quiet);
        let common_seqs = map_clipping_set(common_map, quiet);

        if !quiet {
            eprintln!(
                "ILLUMINACLIP: Using {} prefix pairs, {} forward/reverse sequences, {} forward only sequences, {} reverse only sequences",
                prefix_pairs.len(),
                common_seqs.len(),
                forward_seqs.len(),
                reverse_seqs.len()
            );
        }

        Ok(Self {
            seed_max: (seed_max_miss * 2).max(0) as u32,
            min_palindrome_likelihood: min_palindrome_likelihood as f32,
            min_sequence_likelihood: min_sequence_likelihood as f32,
            min_sequence_overlap,
            min_prefix,
            palindrome_keep_both,
            prefix_pairs,
            forward_seqs,
            reverse_seqs,
            common_seqs,
        })
    }

    fn clip_single(
        &self,
        rec: &RecordView<'_>,
        specific: &[ClippingSeq],
        pack_rec: &mut Vec<u64>,
        quals: &mut Vec<i32>,
        offsets: &mut Vec<i32>,
        likelihood: &mut Vec<f32>,
        merges: &mut Vec<f32>,
    ) -> Option<i32> {
        if specific.is_empty() && self.common_seqs.is_empty() {
            return None;
        }
        pack_seq_external_into(rec.seq, pack_rec);
        rec.quality_as_int(true, quals);
        let mut to_keep: Option<i32> = None;
        for seq in specific {
            let k = seq.reads_seq_compare(
                rec,
                pack_rec,
                self.seed_max,
                self.min_sequence_overlap,
                self.min_sequence_likelihood,
                quals,
                offsets,
                likelihood,
                merges,
            );
            to_keep = min_opt(to_keep, k);
        }
        for seq in &self.common_seqs {
            let k = seq.reads_seq_compare(
                rec,
                pack_rec,
                self.seed_max,
                self.min_sequence_overlap,
                self.min_sequence_likelihood,
                quals,
                offsets,
                likelihood,
                merges,
            );
            to_keep = min_opt(to_keep, k);
        }
        to_keep
    }
}

fn map_clipping_set(map: HashMap<String, Vec<u8>>, quiet: bool) -> Vec<ClippingSeq> {
    let mut entries: Vec<(String, Vec<u8>)> = map.into_iter().collect();
    entries.sort_by(|a, b| a.0.cmp(&b.0));

    let mut unique: HashSet<Vec<u8>> = HashSet::new();
    let mut out = Vec::new();
    for (_name, seq) in entries {
        if unique.contains(&seq) {
            if !quiet {
                eprintln!(
                    "Skipping duplicate Clipping Sequence: '{}'",
                    String::from_utf8_lossy(&seq)
                );
            }
        } else {
            unique.insert(seq.clone());
            out.push(ClippingSeq::new(seq, quiet));
        }
    }
    out
}

impl Trimmer for IlluminaClippingTrimmer {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        scratch: &mut TrimScratch,
    ) -> Result<()> {
        let mut to_keep_f: Option<i32> = None;
        let mut to_keep_r: Option<i32> = None;

        // 1. Palindrome check (only when both F and R are present)
        if recs.len() >= 2 {
            if let (Some(rec1), Some(rec2)) = (recs[0].as_ref(), recs[1].as_ref()) {
                for pair in &self.prefix_pairs {
                    if let Some(to_keep) = pair.palindrome_reads_compare(
                        rec1,
                        rec2,
                        self.seed_max,
                        self.min_palindrome_likelihood,
                        self.min_prefix,
                        scratch,
                    ) {
                        to_keep_f = min_opt(to_keep_f, Some(to_keep));
                        if self.palindrome_keep_both {
                            to_keep_r = min_opt(to_keep_r, Some(to_keep));
                        } else {
                            to_keep_r = Some(0);
                        }
                    }
                }
            }
        }

        // 2. Forward clipping sequences
        if !recs.is_empty() {
            if let Some(rec1) = recs[0].take() {
                if to_keep_f.is_none() || to_keep_f > Some(0) {
                    let k = self.clip_single(
                        &rec1,
                        &self.forward_seqs,
                        &mut scratch.pack_rec1,
                        &mut scratch.quals1,
                        &mut scratch.offsets,
                        &mut scratch.likelihood,
                        &mut scratch.merges,
                    );
                    to_keep_f = min_opt(to_keep_f, k);
                }
                recs[0] = match to_keep_f {
                    Some(k) if k > 0 => Some(rec1.subslice(0, k as usize)?),
                    Some(_) => None,
                    None => Some(rec1),
                };
            }
        }

        // 3. Reverse clipping sequences
        if recs.len() >= 2 {
            if let Some(rec2) = recs[1].take() {
                if to_keep_r.is_none() || to_keep_r > Some(0) {
                    let k = self.clip_single(
                        &rec2,
                        &self.reverse_seqs,
                        &mut scratch.pack_rec2,
                        &mut scratch.quals2,
                        &mut scratch.offsets,
                        &mut scratch.likelihood,
                        &mut scratch.merges,
                    );
                    to_keep_r = min_opt(to_keep_r, k);
                }
                recs[1] = match to_keep_r {
                    Some(k) if k > 0 => Some(rec2.subslice(0, k as usize)?),
                    Some(_) => None,
                    None => Some(rec2),
                };
            }
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn calc_single_mask_matches_java() {
        assert_eq!(calc_single_mask(16), u64::MAX);
        assert_eq!(calc_single_mask(20), u64::MAX);
        assert_eq!(calc_single_mask(15), 0xFFFF_FFFF_FFFF_FFF0);
        assert_eq!(calc_single_mask(1), 0xF000_0000_0000_0000);
    }

    #[test]
    fn calculate_maximum_range_matches_036_no_merge_quirk() {
        let mut merges = Vec::new();
        let vals = [10.0_f32, -2.0_f32, 10.0_f32, -50.0_f32, 5.0_f32];
        // Trimmomatic 0.36 ListIterator bug prevents merging across negative dips.
        assert!((calculate_maximum_range(&vals, &mut merges) - 10.0_f32).abs() < 1e-6);
    }

    #[test]
    fn palindrome_mismatch_uses_integer_division() {
        // Check that qual=9 mismatch gives 0.0 penalty (9/10 == 0 in Java int div), not -0.9!
        let pair = PrefixPair {
            prefix1: b"TACACTCTTTCCCTACACGACGCTCTTCCGATCT".to_vec(),
            prefix2: b"GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT".to_vec(),
        };
        let mut q1 = Vec::new();
        let mut q2 = Vec::new();
        let mut lh = Vec::new();
        // Single mismatch at base 0 of read with qual=9 ('*' - 33 = 9)
        let rec1 = RecordView {
            name: b"r",
            seq: b"A",
            comment: b"",
            qual: b"*",
            head_pos: 0,
            phred_offset: 33,
            owned_qual: None,
        };
        let rec2 = RecordView {
            name: b"r",
            seq: b"A",
            comment: b"",
            qual: b"*",
            head_pos: 0,
            phred_offset: 33,
            owned_qual: None,
        };
        let score = pair.calculate_palindrome_difference_quality(
            &rec1,
            &rec2,
            1,
            pair.prefix1.len(),
            pair.prefix2.len(),
            &mut q1,
            &mut q2,
            &mut lh,
        );
        // ch1='A', raw_ch2='A' -> comp='T' (mismatch), min(9,9)=9, -(9/10)=0
        assert_eq!(score, 0.0_f32);
    }
}
