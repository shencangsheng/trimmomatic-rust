use crate::fastq::{FastqBatch, FastqReader, PairingValidator, RecordView, DEFAULT_BATCH_SIZE};
use crate::stats::TrimStats;
use crate::trim::{TrimScratch, Trimmer};
use anyhow::{bail, Context, Result};
use crossbeam_channel::{bounded, Receiver, Sender};
use libdeflater::{CompressionLvl, Compressor};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::thread;

const WRITER_BUF_SIZE: usize = 256 * 1024;

#[derive(Clone, Copy, PartialEq, Eq)]
enum OutputKind {
    DevNull,
    Gzip,
    Plain,
}

impl OutputKind {
    fn from_path(path: &Path) -> Self {
        if path == Path::new("/dev/null") {
            return Self::DevNull;
        }
        let lower = path
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("")
            .to_ascii_lowercase();
        if lower.ends_with(".gz") {
            Self::Gzip
        } else {
            Self::Plain
        }
    }
}

struct OutputSlot {
    kind: OutputKind,
    writer: Option<BufWriter<File>>,
    wrote_any: bool,
    path: PathBuf,
}

impl OutputSlot {
    fn open(path: &Path) -> Result<Self> {
        let kind = OutputKind::from_path(path);
        let writer = if kind == OutputKind::DevNull {
            None
        } else {
            let f = File::create(path)
                .with_context(|| format!("Failed to create output file {}", path.display()))?;
            Some(BufWriter::with_capacity(WRITER_BUF_SIZE, f))
        };
        Ok(Self {
            kind,
            writer,
            wrote_any: false,
            path: path.to_path_buf(),
        })
    }

    fn write_bytes(&mut self, bytes: &[u8]) -> Result<()> {
        if bytes.is_empty() {
            return Ok(());
        }
        if let Some(w) = self.writer.as_mut() {
            w.write_all(bytes)
                .with_context(|| format!("Failed writing to {}", self.path.display()))?;
            self.wrote_any = true;
        }
        Ok(())
    }

    fn finish(mut self, compress_level: i32) -> Result<()> {
        if let Some(mut w) = self.writer.take() {
            if self.kind == OutputKind::Gzip && !self.wrote_any {
                let lvl = CompressionLvl::new(compress_level)
                    .map_err(|_| anyhow::anyhow!("Invalid compression level: {compress_level}"))?;
                let mut comp = Compressor::new(lvl);
                let bound = comp.gzip_compress_bound(0);
                let mut empty_gz = vec![0u8; bound];
                let n = comp
                    .gzip_compress(&[], &mut empty_gz)
                    .map_err(|e| anyhow::anyhow!("Failed writing empty gzip member: {e:?}"))?;
                w.write_all(&empty_gz[..n])
                    .with_context(|| format!("Failed writing to {}", self.path.display()))?;
            }
            w.flush()
                .with_context(|| format!("Failed flushing {}", self.path.display()))?;
        }
        Ok(())
    }
}

struct EncodedBatch {
    batch_id: u64,
    stats: TrimStats,
    /// For PE: `[1P, 1U, 2P, 2U]`; for SE: `[out, [], [], []]`
    streams: [Vec<u8>; 4],
    trimlog: Vec<u8>,
}

fn encode_stream(
    raw: &[u8],
    kind: OutputKind,
    compressor: &mut Option<Compressor>,
) -> Result<Vec<u8>> {
    if raw.is_empty() || kind == OutputKind::DevNull {
        return Ok(Vec::new());
    }
    match kind {
        OutputKind::DevNull => Ok(Vec::new()),
        OutputKind::Plain => Ok(raw.to_vec()),
        OutputKind::Gzip => {
            let comp = compressor
                .as_mut()
                .ok_or_else(|| anyhow::anyhow!("Gzip compressor not initialized"))?;
            let bound = comp.gzip_compress_bound(raw.len());
            let mut out = vec![0u8; bound];
            let n = comp
                .gzip_compress(raw, &mut out)
                .map_err(|e| anyhow::anyhow!("libdeflater gzip compression failed: {e:?}"))?;
            out.truncate(n);
            Ok(out)
        }
    }
}

fn make_compressor(level: i32, needed: bool) -> Result<Option<Compressor>> {
    if !needed {
        return Ok(None);
    }
    let lvl = CompressionLvl::new(level)
        .map_err(|_| anyhow::anyhow!("Invalid compression level {level} (expected 1..=12)"))?;
    Ok(Some(Compressor::new(lvl)))
}

fn append_trimlog(
    buf: &mut Vec<u8>,
    orig_name: &[u8],
    orig_len: usize,
    kept: Option<&RecordView<'_>>,
) {
    let (len, start_pos, end_pos, trim_tail) = match kept {
        Some(r) => {
            let l = r.seq.len();
            let s = r.head_pos;
            let e = l + s;
            let t = orig_len.saturating_sub(e);
            (l, s, e, t)
        }
        None => (0, 0, 0, 0),
    };
    buf.extend_from_slice(orig_name);
    let _ = writeln!(buf, " {len} {start_pos} {end_pos} {trim_tail}");
}

#[allow(clippy::too_many_arguments)]
pub fn run_pe(
    input1: &Path,
    input2: &Path,
    outputs: [&Path; 4],
    trimmers: Vec<Box<dyn Trimmer>>,
    mut phred_offset: i32,
    trim_log: Option<&Path>,
    summary: Option<&Path>,
    validate_pairs: bool,
    threads: usize,
    compress_level: i32,
    quiet: bool,
) -> Result<()> {
    let mut reader1 = FastqReader::open(input1, phred_offset)?;
    let mut reader2 = FastqReader::open(input2, phred_offset)?;

    if phred_offset == 0 {
        let p1 = reader1.determine_phred_offset();
        let p2 = reader2.determine_phred_offset();
        if p1 == p2 && p1 != 0 {
            if !quiet {
                eprintln!("Quality encoding detected as phred{p1}");
            }
            phred_offset = p1;
            reader1.set_phred_offset(phred_offset);
            reader2.set_phred_offset(phred_offset);
        } else {
            bail!("Error: Unable to detect quality encoding");
        }
    }

    let mut out_slots = [
        OutputSlot::open(outputs[0])?,
        OutputSlot::open(outputs[1])?,
        OutputSlot::open(outputs[2])?,
        OutputSlot::open(outputs[3])?,
    ];
    let out_kinds = [
        out_slots[0].kind,
        out_slots[1].kind,
        out_slots[2].kind,
        out_slots[3].kind,
    ];
    let need_gzip = out_kinds.iter().any(|&k| k == OutputKind::Gzip);

    let mut trimlog_writer = match trim_log {
        Some(p) => {
            let f = File::create(p)
                .with_context(|| format!("Failed to create trimlog {}", p.display()))?;
            Some(BufWriter::with_capacity(WRITER_BUF_SIZE, f))
        }
        None => None,
    };

    let workers = threads.max(1);
    let q_cap = (workers * 2).max(2);
    let trimmers = Arc::new(trimmers);
    let has_trimlog = trimlog_writer.is_some();

    let (work_tx, work_rx): (Sender<(u64, FastqBatch, FastqBatch)>, Receiver<(u64, FastqBatch, FastqBatch)>) =
        bounded(q_cap);
    let (res_tx, res_rx): (Sender<EncodedBatch>, Receiver<EncodedBatch>) = bounded(q_cap);

    let stats_final = thread::scope(|scope| -> Result<TrimStats> {
        // Two parallel reader threads for R1 and R2 decompression.
        let (r1_tx, r1_rx) = bounded::<Result<Option<FastqBatch>>>(q_cap);
        let (r2_tx, r2_rx) = bounded::<Result<Option<FastqBatch>>>(q_cap);

        let r1_handle = scope.spawn(move || loop {
            match reader1.next_batch(DEFAULT_BATCH_SIZE) {
                Ok(Some(b)) => {
                    if r1_tx.send(Ok(Some(b))).is_err() {
                        break;
                    }
                }
                Ok(None) => {
                    let _ = r1_tx.send(Ok(None));
                    break;
                }
                Err(e) => {
                    let _ = r1_tx.send(Err(e));
                    break;
                }
            }
        });

        let r2_handle = scope.spawn(move || loop {
            match reader2.next_batch(DEFAULT_BATCH_SIZE) {
                Ok(Some(b)) => {
                    if r2_tx.send(Ok(Some(b))).is_err() {
                        break;
                    }
                }
                Ok(None) => {
                    let _ = r2_tx.send(Ok(None));
                    break;
                }
                Err(e) => {
                    let _ = r2_tx.send(Err(e));
                    break;
                }
            }
        });

        // Pair feeder thread (also handles -validatePairs in strict input order).
        let feeder_handle = scope.spawn(move || -> Result<()> {
            let mut validator = if validate_pairs {
                Some(PairingValidator::new(quiet))
            } else {
                None
            };
            let mut batch_id = 0u64;
            loop {
                let b1 = r1_rx
                    .recv()
                    .context("R1 reader channel closed unexpectedly")??;
                let b2 = r2_rx
                    .recv()
                    .context("R2 reader channel closed unexpectedly")??;
                match (b1, b2) {
                    (Some(b1), Some(b2)) => {
                        if let Some(v) = validator.as_mut() {
                            let max_len = b1.len().max(b2.len());
                            for i in 0..max_len {
                                let n1 = if i < b1.len() {
                                    Some(b1.view(i).name)
                                } else {
                                    None
                                };
                                let n2 = if i < b2.len() {
                                    Some(b2.view(i).name)
                                } else {
                                    None
                                };
                                if !v.validate_pair(n1, n2) {
                                    break;
                                }
                            }
                        }
                        if work_tx.send((batch_id, b1, b2)).is_err() {
                            break;
                        }
                        batch_id += 1;
                    }
                    _ => break,
                }
            }
            drop(work_tx);
            Ok(())
        });

        // Worker pool: trim + serialize + libdeflate gzip compress.
        let mut worker_handles = Vec::with_capacity(workers);
        for _ in 0..workers {
            let rx = work_rx.clone();
            let tx = res_tx.clone();
            let tr = Arc::clone(&trimmers);
            worker_handles.push(scope.spawn(move || -> Result<()> {
                let mut scratch = TrimScratch::default();
                let mut compressor = make_compressor(compress_level, need_gzip)?;
                let mut raw_bufs = [
                    Vec::with_capacity(128 * 1024),
                    Vec::with_capacity(8 * 1024),
                    Vec::with_capacity(128 * 1024),
                    Vec::with_capacity(8 * 1024),
                ];
                let mut trimlog_buf = Vec::new();

                while let Ok((batch_id, b1, b2)) = rx.recv() {
                    let pair_count = b1.len().min(b2.len());
                    let mut stats = TrimStats::default();
                    for b in &mut raw_bufs {
                        b.clear();
                    }
                    trimlog_buf.clear();

                    for i in 0..pair_count {
                        let r1 = b1.view(i);
                        let r2 = b2.view(i);
                        let orig1_name = r1.name;
                        let orig2_name = r2.name;
                        let orig1_len = r1.seq.len();
                        let orig2_len = r2.seq.len();

                        let mut recs = [Some(r1), Some(r2)];
                        for trimmer in tr.iter() {
                            trimmer.process_records(&mut recs, &mut scratch)?;
                        }

                        let (out1, out2) = match (&recs[0], &recs[1]) {
                            (Some(a), Some(b)) => {
                                if out_kinds[0] != OutputKind::DevNull {
                                    a.write_to(&mut raw_bufs[0]);
                                }
                                if out_kinds[2] != OutputKind::DevNull {
                                    b.write_to(&mut raw_bufs[2]);
                                }
                                (true, true)
                            }
                            (Some(a), None) => {
                                if out_kinds[1] != OutputKind::DevNull {
                                    a.write_to(&mut raw_bufs[1]);
                                }
                                (true, false)
                            }
                            (None, Some(b)) => {
                                if out_kinds[3] != OutputKind::DevNull {
                                    b.write_to(&mut raw_bufs[3]);
                                }
                                (false, true)
                            }
                            (None, None) => (false, false),
                        };

                        stats.log_pe(out1, out2);

                        if has_trimlog {
                            append_trimlog(&mut trimlog_buf, orig1_name, orig1_len, recs[0].as_ref());
                            append_trimlog(&mut trimlog_buf, orig2_name, orig2_len, recs[1].as_ref());
                        }
                    }

                    let streams = [
                        encode_stream(&raw_bufs[0], out_kinds[0], &mut compressor)?,
                        encode_stream(&raw_bufs[1], out_kinds[1], &mut compressor)?,
                        encode_stream(&raw_bufs[2], out_kinds[2], &mut compressor)?,
                        encode_stream(&raw_bufs[3], out_kinds[3], &mut compressor)?,
                    ];

                    if tx
                        .send(EncodedBatch {
                            batch_id,
                            stats,
                            streams,
                            trimlog: if has_trimlog {
                                trimlog_buf.clone()
                            } else {
                                Vec::new()
                            },
                        })
                        .is_err()
                    {
                        break;
                    }
                }
                Ok(())
            }));
        }
        drop(work_rx);
        drop(res_tx);

        // Ordered writer on current scope thread.
        let mut next_id = 0u64;
        let mut pending: BTreeMap<u64, EncodedBatch> = BTreeMap::new();
        let mut total_stats = TrimStats::default();

        while let Ok(eb) = res_rx.recv() {
            pending.insert(eb.batch_id, eb);
            while let Some(ready) = pending.remove(&next_id) {
                for s in 0..4 {
                    out_slots[s].write_bytes(&ready.streams[s])?;
                }
                if let Some(tl) = trimlog_writer.as_mut() {
                    if !ready.trimlog.is_empty() {
                        tl.write_all(&ready.trimlog)
                            .context("Failed writing trimlog")?;
                    }
                }
                total_stats.merge(&ready.stats);
                next_id += 1;
            }
        }

        let _ = r1_handle.join();
        let _ = r2_handle.join();
        feeder_handle
            .join()
            .map_err(|_| anyhow::anyhow!("Feeder thread panicked"))??;
        for h in worker_handles {
            h.join()
                .map_err(|_| anyhow::anyhow!("Worker thread panicked"))??;
        }

        Ok(total_stats)
    })?;

    for slot in out_slots {
        slot.finish(compress_level)?;
    }
    if let Some(mut tl) = trimlog_writer {
        tl.flush().context("Failed flushing trimlog")?;
    }

    let mut summary_file = match summary {
        Some(p) => Some(
            File::create(p)
                .with_context(|| format!("Failed to create summary file {}", p.display()))?,
        ),
        None => None,
    };
    let stats_line = stats_final.format_pe(
        summary_file
            .as_mut()
            .map(|f| f as &mut dyn Write),
    );
    if !quiet {
        eprintln!("{stats_line}");
    }

    Ok(())
}

#[allow(clippy::too_many_arguments)]
pub fn run_se(
    input: &Path,
    output: &Path,
    trimmers: Vec<Box<dyn Trimmer>>,
    mut phred_offset: i32,
    trim_log: Option<&Path>,
    summary: Option<&Path>,
    threads: usize,
    compress_level: i32,
    quiet: bool,
) -> Result<()> {
    let mut reader = FastqReader::open(input, phred_offset)?;
    if phred_offset == 0 {
        let p = reader.determine_phred_offset();
        if p != 0 {
            if !quiet {
                eprintln!("Quality encoding detected as phred{p}");
            }
            phred_offset = p;
            reader.set_phred_offset(phred_offset);
        } else {
            bail!("Error: Unable to detect quality encoding");
        }
    }

    let mut out_slot = OutputSlot::open(output)?;
    let out_kind = out_slot.kind;
    let need_gzip = out_kind == OutputKind::Gzip;

    let mut trimlog_writer = match trim_log {
        Some(p) => {
            let f = File::create(p)
                .with_context(|| format!("Failed to create trimlog {}", p.display()))?;
            Some(BufWriter::with_capacity(WRITER_BUF_SIZE, f))
        }
        None => None,
    };

    let workers = threads.max(1);
    let q_cap = (workers * 2).max(2);
    let trimmers = Arc::new(trimmers);
    let has_trimlog = trimlog_writer.is_some();

    let (work_tx, work_rx): (Sender<(u64, FastqBatch)>, Receiver<(u64, FastqBatch)>) =
        bounded(q_cap);
    let (res_tx, res_rx): (Sender<EncodedBatch>, Receiver<EncodedBatch>) = bounded(q_cap);

    let stats_final = thread::scope(|scope| -> Result<TrimStats> {
        let reader_handle = scope.spawn(move || -> Result<()> {
            let mut batch_id = 0u64;
            while let Some(b) = reader.next_batch(DEFAULT_BATCH_SIZE)? {
                if work_tx.send((batch_id, b)).is_err() {
                    break;
                }
                batch_id += 1;
            }
            drop(work_tx);
            Ok(())
        });

        let mut worker_handles = Vec::with_capacity(workers);
        for _ in 0..workers {
            let rx = work_rx.clone();
            let tx = res_tx.clone();
            let tr = Arc::clone(&trimmers);
            worker_handles.push(scope.spawn(move || -> Result<()> {
                let mut scratch = TrimScratch::default();
                let mut compressor = make_compressor(compress_level, need_gzip)?;
                let mut raw_buf = Vec::with_capacity(128 * 1024);
                let mut trimlog_buf = Vec::new();

                while let Ok((batch_id, b)) = rx.recv() {
                    let mut stats = TrimStats::default();
                    raw_buf.clear();
                    trimlog_buf.clear();

                    for i in 0..b.len() {
                        let r = b.view(i);
                        let orig_name = r.name;
                        let orig_len = r.seq.len();

                        let mut recs = [Some(r)];
                        for trimmer in tr.iter() {
                            trimmer.process_records(&mut recs, &mut scratch)?;
                        }

                        let survived = if let Some(ref kept) = recs[0] {
                            if out_kind != OutputKind::DevNull {
                                kept.write_to(&mut raw_buf);
                            }
                            true
                        } else {
                            false
                        };
                        stats.log_se(survived);

                        if has_trimlog {
                            append_trimlog(&mut trimlog_buf, orig_name, orig_len, recs[0].as_ref());
                        }
                    }

                    let encoded = encode_stream(&raw_buf, out_kind, &mut compressor)?;
                    if tx
                        .send(EncodedBatch {
                            batch_id,
                            stats,
                            streams: [encoded, Vec::new(), Vec::new(), Vec::new()],
                            trimlog: if has_trimlog {
                                trimlog_buf.clone()
                            } else {
                                Vec::new()
                            },
                        })
                        .is_err()
                    {
                        break;
                    }
                }
                Ok(())
            }));
        }
        drop(work_rx);
        drop(res_tx);

        let mut next_id = 0u64;
        let mut pending: BTreeMap<u64, EncodedBatch> = BTreeMap::new();
        let mut total_stats = TrimStats::default();

        while let Ok(eb) = res_rx.recv() {
            pending.insert(eb.batch_id, eb);
            while let Some(ready) = pending.remove(&next_id) {
                out_slot.write_bytes(&ready.streams[0])?;
                if let Some(tl) = trimlog_writer.as_mut() {
                    if !ready.trimlog.is_empty() {
                        tl.write_all(&ready.trimlog)
                            .context("Failed writing trimlog")?;
                    }
                }
                total_stats.merge(&ready.stats);
                next_id += 1;
            }
        }

        reader_handle
            .join()
            .map_err(|_| anyhow::anyhow!("Reader thread panicked"))??;
        for h in worker_handles {
            h.join()
                .map_err(|_| anyhow::anyhow!("Worker thread panicked"))??;
        }

        Ok(total_stats)
    })?;

    out_slot.finish(compress_level)?;
    if let Some(mut tl) = trimlog_writer {
        tl.flush().context("Failed flushing trimlog")?;
    }

    let mut summary_file = match summary {
        Some(p) => Some(
            File::create(p)
                .with_context(|| format!("Failed to create summary file {}", p.display()))?,
        ),
        None => None,
    };
    let stats_line = stats_final.format_se(
        summary_file
            .as_mut()
            .map(|f| f as &mut dyn Write),
    );
    if !quiet {
        eprintln!("{stats_line}");
    }

    Ok(())
}
