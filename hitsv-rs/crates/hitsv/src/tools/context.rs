//! Genomic context utilities. A position contributes once to each overlapping
//! half-open window irrespective of the ratio between width and step.
mod layout;
mod signals;
use super::density::bed;
use crate::{cli::BlockAnalysis, io, reference::Reference, vcf};
use anyhow::{Context, Result, ensure};
use layout::{Layout, Rows};
use rust_htslib::bam::{self, Read};
use std::{
    io::{BufRead, Write},
    path::Path,
};

#[derive(Default, Clone, Copy)]
enum Kind {
    #[default]
    Blank,
    Insertion,
    Deletion,
}
impl Kind {
    fn label(self) -> &'static str {
        match self {
            Self::Blank => "BLANK",
            Self::Insertion => "INS",
            Self::Deletion => "DEL",
        }
    }
}

#[derive(Default, Clone, Copy)]
struct Annotation {
    level: u32,
    high: bool,
    kind: Kind,
}

/// Map repeat levels, supplied VCF records and confidence intervals to
/// the same reference window layout before writing per-block context.
pub fn annotate(
    reference: &Path,
    inputs: &str,
    index: &Path,
    confidence: &Path,
    contig_list: Option<&Path>,
    out: &mut dyn Write,
) -> Result<()> {
    let genome = Reference::open(reference)?;
    let mut lines = io::reader(index)?.lines();
    let header = lines.next().context("empty repeat index")??;
    let mut fields = header.split_whitespace();
    let width = fields.next().context("index window missing")?.parse()?;
    let step = fields.next().context("index step missing")?.parse()?;
    ensure!(width > 0 && step > 0, "zero repeat window or step");
    let layout = Layout { width, step };
    let mut windows = layout.allocate::<Annotation>(&genome, contig_list)?;
    for (i, line) in lines.enumerate() {
        let line = line?;
        if line.is_empty() {
            continue;
        }
        let mut fields = line.split_whitespace();
        let tid = fields
            .next()
            .context("repeat chromosome missing")?
            .parse::<usize>()?;
        let Some(rows) = windows
            .get_mut(tid)
            .with_context(|| format!("repeat index line {} has unknown FASTA ID {tid}", i + 2))?
        else {
            continue;
        };
        let pos = fields
            .next()
            .context("repeat position missing")?
            .parse::<usize>()?;
        let level = fields
            .next()
            .context("repeat level missing")?
            .parse::<u32>()?;
        let row = rows
            .row_mut(pos / step)
            .with_context(|| format!("repeat index line {} out of bounds", i + 2))?;
        row.level = row.level.max(level);
    }
    for input in inputs.split(',') {
        vcf::visit(Path::new(input), |r| {
            if !matches!(r.filter, "PASS" | ".")
                || matches!(r.alternate, "*" | ".")
                || r.info("SVTYPE") == Some("BND")
            {
                return Ok(());
            }
            let tid = genome.id(r.chrom)?;
            let Some(rows) = &mut windows[tid] else {
                return Ok(());
            };
            let alt = r.alternate.split(',').next().unwrap();
            let len = if alt.starts_with('<') {
                r.length()?
            } else {
                alt.len() as i64 - r.reference.len() as i64
            };
            if len.unsigned_abs() < 50 {
                return Ok(());
            }
            let kind = if len > 0 {
                Kind::Insertion
            } else {
                Kind::Deletion
            };
            let span = if alt.starts_with('<') && len < 0 {
                len.unsigned_abs() as usize + 1
            } else {
                r.reference.len()
            };
            let stop = r
                .pos
                .checked_add(span)
                .context("variant coordinate overflow")?;
            ensure!(
                stop <= genome.len_of(r.chrom)?,
                "variant extends past {}",
                r.chrom
            );
            let mut add = |p| -> Result<()> {
                for id in layout.blocks(p, rows.len) {
                    rows.row_mut(id)?.kind = kind;
                }
                Ok(())
            };
            if span < 10 {
                add(r.pos + span / 2)?;
            } else {
                add(r.pos)?;
                add(stop)?;
            }
            Ok(())
        })?;
    }
    bed(confidence, |chr, range| {
        let tid = genome.id(chr)?;
        if let Some(rows) = &mut windows[tid] {
            let stop = range.end.div_ceil(step).min(rows.len);
            for i in range.start / step..stop {
                rows.row_mut(i)?.high = true;
            }
        }
        Ok(())
    })?;
    writeln!(out, "chrID\tstart\tend\tSVType\tregion_ID\tRepeat\tisHIGH")?;
    for (tid, table) in windows.into_iter().enumerate() {
        let Some(rows) = table else { continue };
        for (i, r) in rows.iter().enumerate() {
            let serial = rows.first_id + i;
            let lo = i * step;
            writeln!(
                out,
                "{tid}\t{lo}\t{}\t{}\t{serial}\t{}\t{}\t",
                lo + width,
                r.kind.label(),
                r.level,
                r.high as u8
            )?;
        }
    }
    Ok(())
}

type Counts = [u32; 4];
const CIGAR: usize = 0;
const CLIP: usize = 1;
const DRP: usize = 2;
const DENSE: usize = 3;

struct Windows<'a> {
    layout: Layout,
    rows: &'a mut Rows<Counts>,
}
impl Windows<'_> {
    fn add(&mut self, pos: usize, kind: usize) -> Result<()> {
        for i in self.layout.blocks(pos, self.rows.len) {
            let count = &mut self.rows.row_mut(i)?[kind];
            *count = count.checked_add(1).context("window count exceeds u32")?;
        }
        Ok(())
    }
}

pub fn analyze(cfg: &BlockAnalysis, long: bool, out: &mut dyn Write) -> Result<()> {
    let genome = Reference::open(&cfg.reference)?;
    let mut input = io::sequential(&cfg.bam, &cfg.reference)?;
    let layout = Layout {
        width: cfg.block.get(),
        step: cfg.step.get(),
    };
    let mut bins = layout.allocate::<Counts>(&genome, cfg.contig_list.as_deref())?;
    let contigs = input
        .header()
        .target_names()
        .into_iter()
        .map(std::str::from_utf8)
        .map(|s| s.map(str::to_owned))
        .collect::<Result<Vec<_>, _>>()?;
    let mut current = None;
    let mut seq = vec![];
    let mut packed = Vec::new();
    let mut decoded = Vec::new();
    let mut record = bam::Record::new();
    while let Some(next) = input.read(&mut record) {
        next?;
        let r = &record;
        if r.tid() < 0
            || r.pos() < 0
            || r.is_unmapped()
            || r.is_secondary()
            || r.is_supplementary()
            || r.seq_len() == 0
            || long && r.mapq() < 4
        {
            continue;
        }
        let chr = contigs
            .get(r.tid() as usize)
            .context("missing alignment chromosome")?;
        let tid = genome.id(chr)?;
        let Some(rows) = &mut bins[tid] else {
            continue;
        };
        if current != Some(tid) {
            seq = genome.fetch(chr, 0..genome.len_of(chr)?)?;
            seq.make_ascii_uppercase();
            current = Some(tid);
        }
        decoded.clear();
        crate::dna::append_bam(io::aligned_seq(r, &seq, 0, &mut packed)?, &mut decoded);
        signals::collect(r, chr, &seq, &decoded, long, &mut Windows { layout, rows })?;
    }
    writeln!(
        out,
        "chrID\tpos_begin\tregion_ID\tSIG_CIGAR_N\tSIG_CLIP_N\tSIG_DRP_N\tSIG_SMALL_VAR_N"
    )?;
    for (tid, table) in bins.into_iter().enumerate() {
        let Some(rows) = table else { continue };
        for (i, [c, e, d, s]) in rows.iter().enumerate() {
            let lo = i * layout.step;
            writeln!(
                out,
                "{tid}\t{lo}\t{}\t{c}\t{e}\t{d}\t{s}\t",
                lo + layout.width
            )?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn arbitrary_window_overlap() {
        for (width, step) in [(1, 1), (99, 300), (600, 300), (801, 300)] {
            let layout = Layout { width, step };
            for pos in 0..3000 {
                let expected = (0..10)
                    .filter(|i| (i * step..i * step + width).contains(&pos))
                    .collect::<Vec<_>>();
                assert_eq!(layout.blocks(pos, 10).collect::<Vec<_>>(), expected);
            }
        }
    }
    #[test]
    fn dense_signals_count_affected_bases() {
        let mut s = crate::dense::DenseWindow::default();
        assert_eq!(s.push(10, 19), None);
        assert_eq!(s.push(212, 19), None);
        assert_eq!(s.push(246, 17).map(|(a, b)| a.midpoint(b)), Some(229));
        assert_eq!(s.push(248, 1), None);
    }
}
