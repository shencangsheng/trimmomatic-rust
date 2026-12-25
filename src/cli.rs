use anyhow::{bail, Context, Result};
use std::path::{Path, PathBuf};

pub const VERSION: &str = "0.36-rust-0.1.0";

pub enum Command {
    Version,
    Pe(PeArgs),
    Se(SeArgs),
}

pub struct PeArgs {
    pub inputs: [PathBuf; 2],
    pub outputs: [PathBuf; 4],
    pub trimmers: Vec<String>,
    pub phred_offset: i32,
    pub threads: usize,
    pub compress_level: i32,
    pub trim_log: Option<PathBuf>,
    pub summary: Option<PathBuf>,
    pub validate_pairs: bool,
    pub quiet: bool,
}

pub struct SeArgs {
    pub input: PathBuf,
    pub output: PathBuf,
    pub trimmers: Vec<String>,
    pub phred_offset: i32,
    pub threads: usize,
    pub compress_level: i32,
    pub trim_log: Option<PathBuf>,
    pub summary: Option<PathBuf>,
    pub quiet: bool,
}

pub fn print_usage() {
    eprintln!("Usage: ");
    eprintln!("       PE [-version] [-threads <threads>] [-compress-level <1-12>] [-phred33|-phred64] [-trimlog <trimLogFile>] [-summary <statsSummaryFile>] [-quiet] [-validatePairs] [-basein <inputBase> | <inputFile1> <inputFile2>] [-baseout <outputBase> | <outputFile1P> <outputFile1U> <outputFile2P> <outputFile2U>] <trimmer1>...");
    eprintln!("   or: ");
    eprintln!("       SE [-version] [-threads <threads>] [-compress-level <1-12>] [-phred33|-phred64] [-trimlog <trimLogFile>] [-summary <statsSummaryFile>] [-quiet] <inputFile> <outputFile> <trimmer1>...");
    eprintln!("   or: ");
    eprintln!("       -version");
}

pub fn parse_args(args: &[String]) -> Result<Command> {
    if args.is_empty() {
        bail!("Missing mode (PE, SE, or -version)");
    }

    match args[0].as_str() {
        "-version" => Ok(Command::Version),
        "PE" => parse_pe(&args[1..]),
        "SE" => parse_se(&args[1..]),
        other => bail!("Unknown mode: {other}"),
    }
}

fn auto_threads() -> usize {
    let cpus = num_cpus::get();
    if cpus <= 8 {
        cpus.min(4).max(1)
    } else {
        1
    }
}

fn parse_pe(args: &[String]) -> Result<Command> {
    let mut i = 0;
    let mut phred_offset = 0;
    let mut threads = 0usize;
    let mut compress_level = 6i32;
    let mut base_in: Option<String> = None;
    let mut base_out: Option<String> = None;
    let mut trim_log: Option<PathBuf> = None;
    let mut summary: Option<PathBuf> = None;
    let mut validate_pairs = false;
    let mut quiet = false;
    let mut show_version = false;
    let mut non_opt: Vec<String> = Vec::new();

    while i < args.len() {
        let arg = &args[i];
        i += 1;
        if arg.starts_with('-') {
            match arg.as_str() {
                "-phred33" => phred_offset = 33,
                "-phred64" => phred_offset = 64,
                "-threads" => {
                    let v = args.get(i).context("Missing value for -threads")?;
                    i += 1;
                    threads = v
                        .parse::<usize>()
                        .with_context(|| format!("Invalid -threads value: '{v}'"))?;
                }
                "-compress-level" => {
                    let v = args.get(i).context("Missing value for -compress-level")?;
                    i += 1;
                    compress_level = v
                        .parse::<i32>()
                        .with_context(|| format!("Invalid -compress-level value: '{v}'"))?;
                    if !(1..=12).contains(&compress_level) {
                        bail!("Invalid -compress-level value: {compress_level} (expected 1..=12)");
                    }
                }
                "-trimlog" => {
                    let v = args.get(i).context("Missing value for -trimlog")?;
                    i += 1;
                    trim_log = Some(PathBuf::from(v));
                }
                "-summary" => {
                    let v = args.get(i).context("Missing value for -summary")?;
                    i += 1;
                    summary = Some(PathBuf::from(v));
                }
                "-basein" => {
                    let v = args.get(i).context("Missing value for -basein")?;
                    i += 1;
                    base_in = Some(v.clone());
                }
                "-baseout" => {
                    let v = args.get(i).context("Missing value for -baseout")?;
                    i += 1;
                    base_out = Some(v.clone());
                }
                "-validatePairs" => validate_pairs = true,
                "-quiet" => quiet = true,
                "-version" => show_version = true,
                other => bail!("Unknown option {other}"),
            }
        } else {
            non_opt.push(arg.clone());
        }
    }

    if show_version {
        println!("{VERSION}");
        if non_opt.is_empty() {
            return Ok(Command::Version);
        }
    }

    let required = 1 + if base_in.is_none() { 2 } else { 0 } + if base_out.is_none() { 4 } else { 0 };
    if non_opt.len() < required {
        bail!("Insufficient arguments for PE mode");
    }

    if !quiet {
        eprint!("TrimmomaticPE: Started with arguments:");
        for a in args {
            eprint!(" {a}");
        }
        eprintln!();
    }

    if threads == 0 {
        threads = auto_threads();
        if !quiet && threads > 1 {
            eprintln!("Multiple cores found: Using {threads} threads");
        }
    }

    let mut iter = non_opt.into_iter();
    let inputs = if let Some(bi) = base_in.as_deref() {
        let pair = calculate_templated_input(bi)
            .with_context(|| format!("Unable to determine input files from: {bi}"))?;
        if !quiet {
            eprintln!(
                "Using templated Input files: {} {}",
                pair[0].display(),
                pair[1].display()
            );
        }
        pair
    } else {
        let f1 = iter.next().context("Missing inputFile1")?;
        let f2 = iter.next().context("Missing inputFile2")?;
        [PathBuf::from(f1), PathBuf::from(f2)]
    };

    let outputs = if let Some(bo) = base_out.as_deref() {
        let outs = calculate_templated_output(bo);
        if !quiet {
            eprintln!(
                "Using templated Output files: {} {} {} {}",
                outs[0].display(),
                outs[1].display(),
                outs[2].display(),
                outs[3].display()
            );
        }
        outs
    } else {
        let o1p = iter.next().context("Missing outputFile1P")?;
        let o1u = iter.next().context("Missing outputFile1U")?;
        let o2p = iter.next().context("Missing outputFile2P")?;
        let o2u = iter.next().context("Missing outputFile2U")?;
        [
            PathBuf::from(o1p),
            PathBuf::from(o1u),
            PathBuf::from(o2p),
            PathBuf::from(o2u),
        ]
    };

    let trimmers: Vec<String> = iter.collect();
    Ok(Command::Pe(PeArgs {
        inputs,
        outputs,
        trimmers,
        phred_offset,
        threads,
        compress_level,
        trim_log,
        summary,
        validate_pairs,
        quiet,
    }))
}

fn parse_se(args: &[String]) -> Result<Command> {
    let mut i = 0;
    let mut phred_offset = 0;
    let mut threads = 0usize;
    let mut compress_level = 6i32;
    let mut trim_log: Option<PathBuf> = None;
    let mut summary: Option<PathBuf> = None;
    let mut quiet = false;
    let mut show_version = false;
    let mut non_opt: Vec<String> = Vec::new();

    while i < args.len() {
        let arg = &args[i];
        i += 1;
        if arg.starts_with('-') {
            match arg.as_str() {
                "-phred33" => phred_offset = 33,
                "-phred64" => phred_offset = 64,
                "-threads" => {
                    let v = args.get(i).context("Missing value for -threads")?;
                    i += 1;
                    threads = v
                        .parse::<usize>()
                        .with_context(|| format!("Invalid -threads value: '{v}'"))?;
                }
                "-compress-level" => {
                    let v = args.get(i).context("Missing value for -compress-level")?;
                    i += 1;
                    compress_level = v
                        .parse::<i32>()
                        .with_context(|| format!("Invalid -compress-level value: '{v}'"))?;
                    if !(1..=12).contains(&compress_level) {
                        bail!("Invalid -compress-level value: {compress_level} (expected 1..=12)");
                    }
                }
                "-trimlog" => {
                    let v = args.get(i).context("Missing value for -trimlog")?;
                    i += 1;
                    trim_log = Some(PathBuf::from(v));
                }
                "-summary" => {
                    let v = args.get(i).context("Missing value for -summary")?;
                    i += 1;
                    summary = Some(PathBuf::from(v));
                }
                "-quiet" => quiet = true,
                "-version" => show_version = true,
                other => bail!("Unknown option {other}"),
            }
        } else {
            non_opt.push(arg.clone());
        }
    }

    if show_version {
        println!("{VERSION}");
        if non_opt.is_empty() {
            return Ok(Command::Version);
        }
    }

    if non_opt.len() < 3 {
        bail!("Insufficient arguments for SE mode");
    }

    if !quiet {
        eprint!("TrimmomaticSE: Started with arguments:");
        for a in args {
            eprint!(" {a}");
        }
        eprintln!();
    }

    if threads == 0 {
        threads = auto_threads();
        if !quiet {
            eprintln!("Automatically using {threads} threads");
        }
    }

    let mut iter = non_opt.into_iter();
    let input = PathBuf::from(iter.next().context("Missing inputFile")?);
    let output = PathBuf::from(iter.next().context("Missing outputFile")?);
    let trimmers: Vec<String> = iter.collect();

    Ok(Command::Se(SeArgs {
        input,
        output,
        trimmers,
        phred_offset,
        threads,
        compress_level,
        trim_log,
        summary,
        quiet,
    }))
}

fn extension_split_index(name: &str) -> usize {
    const EXTS: &[&str] = &[".fq", ".fastq", ".txt", ".gz", ".bz2", ".zip"];
    let mut tmp = name;
    loop {
        let mut stripped = false;
        for ext in EXTS {
            if let Some(prefix) = tmp.strip_suffix(ext) {
                tmp = prefix;
                stripped = true;
            }
        }
        if !stripped {
            break;
        }
    }
    tmp.len()
}

fn replace_last(s: &str, needle: &str, replacement: &str) -> Option<String> {
    let idx = s.rfind(needle)?;
    let mut out = String::with_capacity(s.len() - needle.len() + replacement.len());
    out.push_str(&s[..idx]);
    out.push_str(replacement);
    out.push_str(&s[idx + needle.len()..]);
    Some(out)
}

fn split_parent_name(base: &str) -> (Option<&Path>, &str) {
    let p = Path::new(base);
    let name = p.file_name().and_then(|s| s.to_str()).unwrap_or(base);
    (p.parent(), name)
}

pub fn calculate_templated_input(base_str: &str) -> Option<[PathBuf; 2]> {
    const PAIRS: &[(&str, &str)] = &[
        ("_R1_", "_R2_"),
        ("_f", "_r"),
        (".f", ".r"),
        ("_1", "_2"),
        (".1", ".2"),
    ];
    let (parent, name) = split_parent_name(base_str);
    let idx = extension_split_index(name);
    let core = &name[..idx];
    let exts = &name[idx..];
    for &(from, to) in PAIRS {
        if let Some(replaced) = replace_last(core, from, to) {
            let mate_name = format!("{replaced}{exts}");
            let mate_path = match parent {
                Some(dir) if !dir.as_os_str().is_empty() => dir.join(mate_name),
                _ => PathBuf::from(mate_name),
            };
            return Some([PathBuf::from(base_str), mate_path]);
        }
    }
    None
}

pub fn calculate_templated_output(base_str: &str) -> [PathBuf; 4] {
    let (parent, name) = split_parent_name(base_str);
    let idx = extension_split_index(name);
    let core = &name[..idx];
    let exts = &name[idx..];
    let mk = |suffix: &str| {
        let fname = format!("{core}{suffix}{exts}");
        match parent {
            Some(dir) if !dir.as_os_str().is_empty() => dir.join(fname),
            _ => PathBuf::from(fname),
        }
    };
    [mk("_1P"), mk("_1U"), mk("_2P"), mk("_2U")]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn baseout_matches_trimmomatic_036() {
        let outs = calculate_templated_output("/tmp/sample.trimmed.1.fastq.gz");
        assert_eq!(outs[0], PathBuf::from("/tmp/sample.trimmed.1_1P.fastq.gz"));
        assert_eq!(outs[1], PathBuf::from("/tmp/sample.trimmed.1_1U.fastq.gz"));
        assert_eq!(outs[2], PathBuf::from("/tmp/sample.trimmed.1_2P.fastq.gz"));
        assert_eq!(outs[3], PathBuf::from("/tmp/sample.trimmed.1_2U.fastq.gz"));
    }

    #[test]
    fn basein_matches_trimmomatic_036() {
        let ins = calculate_templated_input("/data/s_R1_001.fastq.gz").expect("pair");
        assert_eq!(ins[0], PathBuf::from("/data/s_R1_001.fastq.gz"));
        assert_eq!(ins[1], PathBuf::from("/data/s_R2_001.fastq.gz"));
    }
}
