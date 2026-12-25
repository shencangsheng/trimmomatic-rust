# trimmomatic-rust

High-performance Rust port of **Trimmomatic 0.36** designed for **100% byte-identical** decompressed FASTQ output compared with upstream Java Trimmomatic 0.36 (`Trimmomatic-pigz`), with zero JVM overhead and multi-threaded `libdeflate` gzip compression.

## Architecture

- **Contiguous batch reader (`zlib-ng`)**: Two parallel reader threads (PE mode) decompress R1/R2 into 4,096-record contiguous byte-slice batches with zero per-read heap allocations.
- **Zero-allocation trimming workers**: Thread pool executes exact 1:1 ports of all 14 Trimmomatic 0.36 trimmers using reusable thread-local scratch buffers.
- **Parallel `libdeflate` gzip compression**: Each worker compresses surviving batches directly into standalone valid gzip members (standard multi-member `.fastq.gz`, fully compatible with `gzip`, `pigz`, `bwa`, `fastqc`, etc.).
- **Ordered writer & `/dev/null` fast path**: Single writer thread reorders batches by `batch_id` via `BTreeMap` for strict input-order preservation. Outputs directed to `/dev/null` automatically skip both serialization and compression.

## Benchmark (Linux CentOS 7)

![CentOS 7 Performance Benchmark](docs/benchmark-centos7.svg)

Test environment: CentOS Linux 7 (`x86_64`, `glibc 2.17`), 20 CPU / 36 GiB container, `50,534,869` paired-end reads (`4.4 GiB` R1 + `3.6 GiB` R2), `-threads 20 -phred33 ILLUMINACLIP:TruSeq3-PE.fa:2:30:10:8:true LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:51` (`1U`/`2U` to `/dev/null` on `trimmomatic-rust`, `-compress-level 6`).

| Metric | Java 0.36 (`fastqsplitter` + 5× `Trimmomatic-pigz`) | `trimmomatic-rust` (`0.36-rust-0.1.0`) |
| --- | --- | --- |
| Wall-clock time | `434.74 s` (`7m 15s`) | **`61.03 s` (`1m 01s`, 7.12× faster)** |
| Average CPU (20 cores) | `11.76` cores (`58.8%`) | **`18.51` cores (`92.6%`)** |
| Peak RSS memory | `24.26 GiB` | **`0.27 GiB` (`276.1 MiB`, 90× lower)** |
| `trimmed_1P.fastq.gz` | `4.0 GiB` | **`3.8 GiB`** (`4,051,302,332 B`) |
| `trimmed_2P.fastq.gz` | `3.2 GiB` | **`3.1 GiB`** (`3,249,387,086 B`) |
| Temporary split disk | 5 shard FASTQ pairs | **None** |
| Surviving read counts | `49,001,264` both / `596,291` 1U / `877,565` 2U / `59,749` dropped | **Identical (`gzip -t` OK)** |

### Multi-Core Scaling & Marginal Cost

![Multi-Core Scaling & Marginal Cost](docs/scaling-centos7.svg)

Serial container runs (`--cpus N --memory 8000m`) on the same `50,534,869`-pair dataset (`1P=4,051,302,332 B`, `2P=3,249,387,086 B` across all tiers):

| Cores | Wall-clock time | Speedup (vs 8c) | Avg CPU (Util) | Allocated (`core·s`) | Marginal gain (`s/core`) | Peak RSS |
| --- | --- | --- | --- | --- | --- | --- |
| 6 | `178.85 s` (`2m 59s`) | `0.76×` | `6.00 / 6` (`100.0%`) | `1073.1` | — | `88.5 MiB` |
| 8 | `135.13 s` (`2m 15s`) | `1.00×` | `7.99 / 8` (`99.9%`) | `1081.0` | `21.86` (6→8c) | `115.2 MiB` |
| **12** | **`90.84 s` (`1m 31s`)** | **`1.49×`** | **`11.98 / 12` (`99.8%`)** | **`1090.1`** | `11.07` (8→12c) | `169.2 MiB` |
| 16 | `72.04 s` (`1m 12s`) | `1.88×` | `15.86 / 16` (`99.1%`) | `1152.6` | `4.70` (12→16c) | `223.0 MiB` |
| 20* | `61.03 s` (`1m 01s`) | `2.21×` | `18.51 / 20` (`92.6%`) | `1220.6` | `2.75` (16→20c) | `276.1 MiB` |

> `*` 20-core row is from the prior solo benchmark run (`36 GiB` container).

- **Multi-sample / high-concurrency**: `8 cores / 4 GiB` keeps `99.9%` utilization and minimizes core·seconds (while avoiding disk I/O contention).
- **Single-sample / TAT**: `12 cores / 4 GiB` sits at the near-linear knee (`+1.6%` core·seconds vs 6c); `16 cores / 4 GiB` trades `+5.7%` core·seconds for `72.0 s` wall time.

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
