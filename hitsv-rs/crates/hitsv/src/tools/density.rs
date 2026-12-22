//! Alignment entropy (the upstream command reports KLD) and per-region
//! small variant density. All reference ranges here use BED coordinates.
use crate::{io, reference::Reference, vcf};
use anyhow::{Context, Result, ensure};
use rust_htslib::bam::{self, Read};
use std::{
    collections::HashMap,
    io::{BufRead, Write},
    ops::Range,
    path::Path,
};

pub(super) fn bed(
    path: &Path,
    mut visit: impl FnMut(&str, Range<usize>) -> Result<()>,
) -> Result<()> {
    let mut first = true;
    for (n, line) in io::reader(path)?.lines().enumerate() {
        let s = line?;
        let s = s.trim();
        if s.is_empty()
            || s.starts_with('#')
            || s.starts_with("track ")
            || s.starts_with("browser ")
        {
            continue;
        }
        let fields = s.split_whitespace().collect::<Vec<_>>();
        ensure!(
            fields.len() >= 3,
            "{}:{} missing BED coordinates",
            path.display(),
            n + 1
        );
        if first && fields[1].to_ascii_lowercase().contains("start") {
            first = false;
            continue;
        }
        first = false;
        let parse = |x: &str| {
            x.parse::<usize>()
                .with_context(|| format!("{}:{} invalid BED coordinate {x}", path.display(), n + 1))
        };
        let (lo, hi) = (parse(fields[1])?, parse(fields[2])?);
        ensure!(
            lo <= hi,
            "{}:{} reversed BED interval",
            path.display(),
            n + 1
        );
        if lo < hi {
            visit(fields[0], lo..hi).with_context(|| format!("{}:{}", path.display(), n + 1))?;
        }
    }
    Ok(())
}

fn alignments(
    bam: &mut bam::IndexedReader,
    chr: &str,
    range: Range<usize>,
    mut f: impl FnMut(&bam::Record) -> Result<()>,
) -> Result<()> {
    let id = bam
        .header()
        .tid(chr.as_bytes())
        .with_context(|| format!("missing BAM contig {chr}"))?;
    bam.fetch((id, range.start as i64, range.end as i64))?;
    let mut read = bam::Record::new();
    while let Some(decoded) = bam.read(&mut read) {
        decoded?;
        if read.is_secondary()
            || read.is_unmapped()
            || read.mapq() < 4
            || read.pos() < 0
            || (read.is_supplementary() && read.seq_len() < 1200)
        {
            continue;
        }
        io::alignment_summary(&read)?;
        f(&read)?;
    }
    Ok(())
}

#[derive(Default, Debug)]
struct Counts {
    reads: usize,
    matches: usize,
    snps: usize,
    ins: usize,
    del: usize,
    ins_len: usize,
    del_len: usize,
}
impl Counts {
    fn collect(&mut self, read: &bam::Record, lo: usize, reference: &[u8]) -> Result<()> {
        self.reads += 1;
        let seq = read.seq();
        let (mut q, mut t) = (0, read.pos() as usize);
        let hi = lo + reference.len();
        for op in read.raw_cigar() {
            let n = (op >> 4) as usize;
            let overlap = t.max(lo)..(t + n).min(hi);
            match op & 15 {
                0 | 7 | 8 => {
                    ensure!(q + n <= read.seq_len(), "truncated aligned sequence");
                    for pos in overlap {
                        if seq[q + pos - t].eq_ignore_ascii_case(&reference[pos - lo]) {
                            self.matches += 1;
                        } else {
                            self.snps += 1;
                        }
                    }
                    q += n;
                    t += n;
                }
                1 => {
                    if lo < t && t < hi {
                        self.ins += 1;
                        self.ins_len += n;
                    }
                    q += n;
                }
                2 => {
                    if !overlap.is_empty() {
                        self.del += 1;
                        self.del_len += overlap.len();
                    }
                    t += n;
                }
                3 => t += n,
                4 => q += n,
                _ => {}
            }
        }
        Ok(())
    }
    fn write(&self, len: usize, out: &mut dyn Write) -> Result<()> {
        let Self {
            reads,
            matches,
            snps,
            ins,
            del,
            ins_len,
            del_len,
        } = *self;
        let errors = snps + ins + del;
        let identity = |den: usize| (matches as f64 / (den as f64 + 0.001)) as f32;
        let avg = |v: usize| v as f32 / reads.max(1) as f32;
        writeln!(
            out,
            concat!(
                "I1={:.6};T2={:.6}\tAVE_MIS_BASE={:.6};AVE_M_BASE={:.6}\t",
                "R_LEN={};N_read={};N_SNP={};N_match_base={};N_INS={};N_DEL={};len_INS={};len_DEL={}"
            ),
            identity(matches + snps),
            identity(matches + errors),
            avg(errors),
            avg(matches),
            len,
            reads,
            snps,
            matches,
            ins,
            del,
            ins_len,
            del_len
        )?;
        Ok(())
    }
}

pub fn density(regions: &Path, reference: &Path, reads: &Path, out: &mut dyn Write) -> Result<()> {
    let mut bam = io::indexed(reads, reference)?;
    let genome = Reference::open(reference)?;
    bed(regions, |chr, range| {
        let seq = genome.fetch(chr, range.clone())?;
        for (label, margin) in [("FULL", 0), ("PART", 500)] {
            let len = range.len().saturating_sub(margin * 2);
            let mut counts = Counts::default();
            if len > 0 {
                let lo = range.start + margin;
                alignments(&mut bam, chr, lo..lo + len, |r| {
                    counts.collect(r, lo, &seq[margin..margin + len])
                })?;
            }
            write!(out, "R_{label} [{chr}:{}-{}]\t", range.start, range.end)?;
            counts.write(len, out)?;
        }
        Ok(())
    })
}

const STEP: usize = 10;
#[derive(Default)]
struct Window {
    depth_delta: i64,
    breakpoints: usize,
    truth: [u32; 2],
}
#[derive(Clone, Copy)]
struct Breakpoint {
    pos: usize,
    deletion: bool,
    copies: u32,
}

fn collect_signals(windows: &mut [Window], r: &bam::Record, lo: usize, min: usize) {
    let start = r.pos() as usize;
    let mut t = start;
    let mut breaks = Vec::new();
    for &op in r.raw_cigar() {
        let n = (op >> 4) as usize;
        if matches!(op & 15, 1 | 2) && n >= min {
            breaks.push(t);
            if op & 15 == 2 {
                breaks.push(t + n);
            }
        }
        if matches!(op & 15, 0 | 2 | 3 | 7 | 8) {
            t += n;
        }
    }
    // reads spanning the complete window, with one base beyond both ends
    let first = (start + 1).saturating_sub(lo).div_ceil(STEP);
    let end = ((t.saturating_sub(lo + 1)) / STEP).min(windows.len());
    if first >= end {
        return;
    }
    windows[first].depth_delta += 1;
    if let Some(w) = windows.get_mut(end) {
        w.depth_delta -= 1;
    }
    let mut previous = None;
    for p in breaks {
        if p < lo {
            continue;
        }
        let bin = (p - lo) / STEP;
        if (first..end).contains(&bin) && previous != Some(bin) {
            windows[bin].breakpoints += 1;
            previous = Some(bin);
        }
    }
}

fn score(windows: &[Window]) -> f64 {
    let mut depth = 0i64;
    let mut total = 0.;
    for w in windows {
        depth += w.depth_delta;
        if depth == 0 {
            continue;
        }
        debug_assert!(depth >= w.breakpoints as i64);
        let p = (w.breakpoints as f32 / depth as f32) as f64;
        let expected = w.truth[0].max(w.truth[1]).min(2) as f64 / 2.;
        let term = |p: f64, pa: f64| p * ((p + 0.01) / (pa + 0.01)).ln();
        total += term(p, expected) + term(1. - p, 1. - expected);
    }
    total
}

/// Compute the legacy window statistic for each requested interval.
/// Accumulate spanning-read depth by endpoint differences. A read can
/// vote at most once in one breakpoint bin.
pub fn entropy(
    regions: &Path,
    reference: &Path,
    truth: &Path,
    reads: &Path,
    min: usize,
    out: &mut dyn Write,
) -> Result<()> {
    let mut bam = io::indexed(reads, reference)?;
    let genome = Reference::open(reference)?;
    let mut variants = HashMap::<String, Vec<Breakpoint>>::new();
    vcf::visit(truth, |r| {
        if !matches!(r.filter, "PASS" | ".") || r.alternate.starts_with('*') {
            return Ok(());
        }
        let len = r.length()?;
        if len.unsigned_abs() < min as u64 {
            return Ok(());
        }
        let copies = r
            .sample(0, "GT")
            .context("truth VCF requires GT in the first sample")?
            .split(['|', '/'])
            .filter(|&x| x == "1")
            .count() as u32;
        if copies == 0 {
            return Ok(());
        }
        let deletion = r.info("SVTYPE").map_or(len < 0, |x| x != "INS");
        let list = variants.entry(r.chrom.into()).or_default();
        let p = Breakpoint {
            pos: r.pos,
            deletion,
            copies,
        };
        list.push(p);
        if deletion {
            list.push(Breakpoint {
                pos: r
                    .pos
                    .checked_add(len.unsigned_abs() as usize)
                    .context("variant end overflow")?,
                ..p
            });
        }
        Ok(())
    })?;
    for v in variants.values_mut() {
        v.sort_unstable_by_key(|x| x.pos);
    }
    bed(regions, |chr, range| {
        ensure!(
            range.end <= genome.len_of(chr)?,
            "interval past chromosome end"
        );
        let mut windows = std::iter::repeat_with(Window::default)
            .take(range.len().div_ceil(STEP))
            .collect::<Vec<_>>();
        alignments(&mut bam, chr, range.clone(), |r| {
            collect_signals(&mut windows, r, range.start, min);
            Ok(())
        })?;
        if let Some(points) = variants.get(chr) {
            let start = points.partition_point(|p| p.pos < range.start);
            for b in points[start..].iter().take_while(|b| b.pos < range.end) {
                windows[(b.pos - range.start) / STEP].truth[b.deletion as usize] += b.copies;
            }
        }
        writeln!(
            out,
            "{chr}:{}-{}\t{:.6}\t{}",
            range.start,
            range.end,
            score(&windows),
            windows.len()
        )?;
        Ok(())
    })
}
