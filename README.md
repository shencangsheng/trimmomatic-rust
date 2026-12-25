# trimmomatic-rust

High-performance Rust port of **Trimmomatic 0.36** designed for **100% byte-identical** decompressed FASTQ output compared with upstream Java Trimmomatic 0.36 (`Trimmomatic-pigz`), with zero JVM overhead and multi-threaded `libdeflate` gzip compression.

## Architecture

- **Contiguous batch reader (`zlib-ng`)**: Two parallel reader threads (PE mode) decompress R1/R2 into 4,096-record contiguous byte-slice batches with zero per-read heap allocations.
- **Zero-allocation trimming workers**: Thread pool executes exact 1:1 ports of all 14 Trimmomatic 0.36 trimmers using reusable thread-local scratch buffers.
- **Parallel `libdeflate` gzip compression**: Each worker compresses surviving batches directly into standalone valid gzip members (standard multi-member `.fastq.gz`, fully compatible with `gzip`, `pigz`, `bwa`, `fastqc`, etc.).
- **Ordered writer & `/dev/null` fast path**: Single writer thread reorders batches by `batch_id` via `BTreeMap` for strict input-order preservation. Outputs directed to `/dev/null` automatically skip both serialization and compression.

## Trimmomatic 0.36 Exact Parity

Validated byte-for-byte (decompressed `sha256`) against `trimmomatic-0.36-pigz.jar` across PE, P21S, and SE modes, including 0.36-specific behaviors:
- `ILLUMINACLIP` `calculateMaximumRange` `ListIterator` behavior (does not merge negative dips across runs, unlike 0.38/0.39).
- `ILLUMINACLIP` palindrome mismatch integer division (`-qual / 10` before widening to `f32`).
- `TrailingTrimmer` loop bound (`i > 0`, dropping 1-base reads).
- `N` base quality zeroing (`zero_ns = true`) for trimmers.

## Supported Modes & Trimmers

- Modes: `PE`, `SE`, `-version`
- Options: `-threads <n>`, `-compress-level <1-12>` (default `6`), `-phred33`, `-phred64`, `-basein <path>`, `-baseout <path>`, `-trimlog <path>`, `-summary <path>`, `-validatePairs`, `-quiet`
- Trimmers (all 14): `ILLUMINACLIP`, `LEADING`, `TRAILING`, `SLIDINGWINDOW`, `MINLEN`, `MAXLEN`, `CROP`, `HEADCROP`, `TAILCROP`, `AVGQUAL`, `BASECOUNT`, `MAXINFO`, `TOPHRED33`, `TOPHRED64`

> Note: Input compression supports plain FASTQ and `.gz` (multi-member supported). `.bz2`/`.zip` are not currently supported.

## Build

```bash
cargo test
cargo build --release
```

Prebuilt static Linux (`x86_64-unknown-linux-musl`) and macOS (`aarch64-apple-darwin`) binaries are built via GitHub Actions.

## Usage

```bash
# Paired-end (skip unused unpaired outputs)
trimmomatic-rust PE -threads 20 -phred33 \
  input_R1.fastq.gz input_R2.fastq.gz \
  trimmed_1P.fastq.gz /dev/null \
  trimmed_2P.fastq.gz /dev/null \
  ILLUMINACLIP:TruSeq3-PE.fa:2:30:10:8:true \
  LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:51

# Single-end
trimmomatic-rust SE -threads 8 -phred33 \
  input.fastq.gz trimmed.fastq.gz \
  ILLUMINACLIP:TruSeq3-SE.fa:2:30:10:8:true \
  LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:51
```

## License

Licensed under the **MIT + No Capture License (MITNC-1.1)** (`SPDX-License-Identifier: LicenseRef-MITNC-1.1`, Source-Available / Not OSI Open Source) — see [LICENSE](LICENSE) for full terms.
