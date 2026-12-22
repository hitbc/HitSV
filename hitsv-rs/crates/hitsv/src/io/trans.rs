//! Mirror main.cpp:transLocation_read_main. The optional restricted path
//! collects reciprocal mate coordinates for one contig before querying CRAM.
//! Distant anchors for this caller are interchromosomal or >200 kb apart.
use super::{check_output, indexed, primary, sequential, temp_for};
use anyhow::{Context, Result, ensure};
use rust_htslib::bam::{self, Read};
use rust_htslib::tpool::ThreadPool;
use rustc_hash::FxHashSet;
use std::{
    io::{Read as _, Seek, SeekFrom},
    path::Path,
};

fn emit(dst: &mut bam::Writer, record: &mut bam::Record) -> Result<u64> {
    if !primary(record)
        || record.tid() < 0
        || record.mtid() < 0
        || record.pos() == record.mpos()
        || (1..=5000).contains(&record.insert_size().unsigned_abs())
    {
        return Ok(0);
    }
    let (tid, pos) = (record.tid(), record.pos());
    record.set_tid(record.mtid());
    record.set_mtid(tid);
    record.set_pos(record.mpos());
    record.set_mpos(pos);
    dst.write(record)?;
    Ok(1)
}

/// The extraction pass has one ordered consumer. Both codecs draw work
/// from the *same* HTSlib pool. Running two independent pools would double
/// the requested concurrency, and splitting pairs by chromosome would
/// change output order and require random access to the full input.
fn writer(path: &Path, src: &mut impl Read, threads: usize) -> Result<bam::Writer> {
    let header = bam::Header::from_template(src.header());
    let mut dst = bam::Writer::from_path(path, &header, bam::Format::Bam)?;
    let workers = threads.saturating_sub(1);
    if workers != 0 {
        // rust-htslib retains clones on both handles until they close.
        ensure!(workers <= i32::MAX as usize / 2, "too many HTS workers");
        let pool = ThreadPool::new(workers as u32).context("create shared HTS codec pool")?;
        src.set_thread_pool(&pool)
            .context("enable parallel read decoding")?;
        dst.set_thread_pool(&pool)
            .context("enable parallel BAM encoding")?;
        tracing::info!(workers, "started shared codec pool");
    }
    Ok(dst)
}

/// rust-htslib closes BAM writers in Drop and does not propagate the close
/// status. Before publishing a file, check that the final BGZF block made
/// it to disk. This detects a missing terminator, not internal corruption.
fn check_terminator(mut file: &std::fs::File) -> Result<()> {
    const EOF: [u8; 28] = [
        31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    ];
    let mut buf = [0; EOF.len()];
    file.seek(SeekFrom::End(-(EOF.len() as i64)))
        .context("locate BAM terminator")?;
    file.read_exact(&mut buf).context("read BAM terminator")?;
    ensure!(buf == EOF, "BAM output was not finalized");
    Ok(())
}

/// Restrict extraction to mates pointing back to the requested chromosome.
/// Group the sorted remote coordinates for I/O, then require a reciprocal
/// key before swapping an alignment into the output.
fn reciprocal(src: &mut bam::IndexedReader, chrom: &str, dst: &mut bam::Writer) -> Result<u64> {
    let tid = src
        .header()
        .tid(chrom.as_bytes())
        .with_context(|| format!("chromosome {chrom} not present in short-read header"))?;
    src.fetch(tid)?;
    let mut r = bam::Record::new();
    let mut anchors = FxHashSet::default();
    while let Some(next) = src.read(&mut r) {
        next.context("decode distant pair anchor")?;
        if primary(&r)
            && !r.is_unmapped()
            && !r.is_mate_unmapped()
            && r.pos() >= 0
            && r.mtid() >= 0
            && r.mpos() >= 0
            && (r.tid() != r.mtid() || r.pos().abs_diff(r.mpos()) > 200_000)
        {
            anchors.insert((r.mtid(), r.mpos(), r.pos()));
        }
    }
    let mut targets = anchors.iter().map(|&(t, p, _)| (t, p)).collect::<Vec<_>>();
    targets.sort_unstable();
    targets.dedup();
    tracing::info!(
        chrom,
        anchors = anchors.len(),
        targets = targets.len(),
        "indexing reciprocal pairs"
    );
    let (mut start, mut written) = (0, 0);
    while start < targets.len() {
        let (remote, lo) = targets[start];
        let mut hi = lo;
        start += 1;
        while start < targets.len() && targets[start].0 == remote && targets[start].1 <= hi + 30_000
        {
            hi = targets[start].1;
            start += 1;
        }
        src.fetch((remote, lo, hi + 1))?;
        while let Some(next) = src.read(&mut r) {
            next.context("decode reciprocal mate")?;
            // Fetch can return overlaps starting before lo, including records
            // already seen in the preceding interval.
            if r.mtid() == tid as i32
                && (lo..=hi).contains(&r.pos())
                && anchors.contains(&(r.tid(), r.pos(), r.mpos()))
            {
                written += emit(dst, &mut r)?;
            }
        }
        if start == targets.len() || targets[start].0 != remote {
            tracing::info!(
                remote,
                processed = start,
                written,
                "finished remote chromosome"
            );
        }
    }
    Ok(written)
}

/// Extract the same mate-coordinate records at any thread count. A
/// restricted extraction requires an index. Full scans can stream the input.
pub fn trans_reads(
    reference: &Path,
    bam: &Path,
    output: &Path,
    mate_chr: Option<&str>,
    threads: usize,
) -> Result<()> {
    check_output(output, &[reference, bam])?;
    let tmp = temp_for(output)?;
    let written = if let Some(chrom) = mate_chr {
        let mut src = indexed(bam, reference)?;
        let mut dst = writer(tmp.path(), &mut src, threads)?;
        reciprocal(&mut src, chrom, &mut dst)?
    } else {
        let mut src = sequential(bam, reference)?;
        let mut dst = writer(tmp.path(), &mut src, threads)?;
        let mut record = bam::Record::new();
        let mut written = 0;
        while let Some(result) = src.read(&mut record) {
            result.with_context(|| format!("decode {}", bam.display()))?;
            written += emit(&mut dst, &mut record)?;
        }
        written
    };
    check_terminator(tmp.as_file()).with_context(|| format!("finalize {}", output.display()))?;
    tmp.persist(output)
        .with_context(|| format!("publish {}", output.display()))?;
    tracing::info!(written, "extracted translocation reads");
    Ok(())
}
