pub mod basic;
pub mod illuminaclip;

use crate::fastq::RecordView;
use anyhow::{bail, Result};

/// Reusable thread-local scratch buffers so trimming performs zero per-read heap allocations.
#[derive(Default)]
pub struct TrimScratch {
    pub quals1: Vec<i32>,
    pub quals2: Vec<i32>,
    pub pack_rec1: Vec<u64>,
    pub pack_rec2: Vec<u64>,
    pub pack_tmp: Vec<u8>,
    pub offsets: Vec<i32>,
    pub likelihood: Vec<f32>,
    pub merges: Vec<f32>,
}

pub trait Trimmer: Send + Sync {
    fn process_records<'a>(
        &self,
        recs: &mut [Option<RecordView<'a>>],
        scratch: &mut TrimScratch,
    ) -> Result<()>;
}

/// Exact port of `TrimmerFactory.java`.
pub fn make_trimmer(desc: &str, quiet: bool) -> Result<Box<dyn Trimmer>> {
    let (name, args) = match desc.find(':') {
        Some(idx) if idx > 0 => {
            if idx < desc.len() - 1 {
                (&desc[..idx], &desc[idx + 1..])
            } else {
                (&desc[..idx], "")
            }
        }
        _ => (desc, ""),
    };

    match name {
        "ILLUMINACLIP" => Ok(Box::new(illuminaclip::IlluminaClippingTrimmer::from_args(
            args, quiet,
        )?)),
        "LEADING" => Ok(Box::new(basic::LeadingTrimmer::from_args(args)?)),
        "TRAILING" => Ok(Box::new(basic::TrailingTrimmer::from_args(args)?)),
        "HEADCROP" => Ok(Box::new(basic::HeadCropTrimmer::from_args(args)?)),
        "TAILCROP" => Ok(Box::new(basic::TailCropTrimmer::from_args(args)?)),
        "CROP" => Ok(Box::new(basic::CropTrimmer::from_args(args)?)),
        "SLIDINGWINDOW" => Ok(Box::new(basic::SlidingWindowTrimmer::from_args(args)?)),
        "MAXINFO" => Ok(Box::new(basic::MaxInfoTrimmer::from_args(args)?)),
        "MINLEN" => Ok(Box::new(basic::MinLenTrimmer::from_args(args)?)),
        "MAXLEN" => Ok(Box::new(basic::MaxLenTrimmer::from_args(args)?)),
        "AVGQUAL" => Ok(Box::new(basic::AvgQualTrimmer::from_args(args)?)),
        "BASECOUNT" => Ok(Box::new(basic::BaseCountTrimmer::from_args(args)?)),
        "TOPHRED33" => Ok(Box::new(basic::ToPhred33Trimmer)),
        "TOPHRED64" => Ok(Box::new(basic::ToPhred64Trimmer)),
        _ => bail!("Unknown trimmer: {name}"),
    }
}
