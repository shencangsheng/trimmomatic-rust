mod cli;
mod fasta;
mod fastq;
mod pipeline;
mod stats;
mod trim;

use anyhow::Result;
use cli::{parse_args, print_usage, Command, VERSION};
use std::env;
use std::process::ExitCode;
use trim::make_trimmer;

fn run() -> Result<()> {
    let args: Vec<String> = env::args().skip(1).collect();
    let cmd = match parse_args(&args) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("{e}");
            print_usage();
            std::process::exit(1);
        }
    };

    match cmd {
        Command::Version => {
            println!("{VERSION}");
        }
        Command::Pe(pe) => {
            let mut trimmers = Vec::with_capacity(pe.trimmers.len());
            for desc in &pe.trimmers {
                trimmers.push(make_trimmer(desc, pe.quiet)?);
            }
            let out_refs = [
                pe.outputs[0].as_path(),
                pe.outputs[1].as_path(),
                pe.outputs[2].as_path(),
                pe.outputs[3].as_path(),
            ];
            pipeline::run_pe(
                &pe.inputs[0],
                &pe.inputs[1],
                out_refs,
                trimmers,
                pe.phred_offset,
                pe.trim_log.as_deref(),
                pe.summary.as_deref(),
                pe.validate_pairs,
                pe.threads,
                pe.compress_level,
                pe.quiet,
            )?;
            if !pe.quiet {
                eprintln!("TrimmomaticPE: Completed successfully");
            }
        }
        Command::Se(se) => {
            let mut trimmers = Vec::with_capacity(se.trimmers.len());
            for desc in &se.trimmers {
                trimmers.push(make_trimmer(desc, se.quiet)?);
            }
            pipeline::run_se(
                &se.input,
                &se.output,
                trimmers,
                se.phred_offset,
                se.trim_log.as_deref(),
                se.summary.as_deref(),
                se.threads,
                se.compress_level,
                se.quiet,
            )?;
            if !se.quiet {
                eprintln!("TrimmomaticSE: Completed successfully");
            }
        }
    }

    Ok(())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("Error: {e:#}");
            ExitCode::FAILURE
        }
    }
}
