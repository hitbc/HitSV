//! Build a block of short-read evidence in coordinate order. Only
//! compressed metadata and selected signal indices outlive this scan.
use super::{ReadInfo, Segment, filter, integer, reference};
use crate::{
    call::Chromosome,
    call::srs::signal::{Kind, Pair, Signals, combine_duplicates},
    io, repeats,
    stats::Stats,
};
use anyhow::{Context, Result, ensure};
use rust_htslib::bam::{self, Read};
use std::ops::Range;

#[derive(Default)]
struct Scan {
    total: usize,
    shared: usize,
    patched: usize,
    high_quality: usize,
    signals: Signals,
    bases: Vec<u8>,
    packed: Vec<u8>,
}

impl Segment {
    fn reset(&mut self, tid: u32, range: &Range<usize>, genome: &[u8], stats: &Stats) {
        self.tid = tid;
        self.signal_ids.clear();
        self.unmapped.clear();
        self.trans.clear();
        self.pairs.clear();
        self.coverage.clear();
        self.coverage.resize(range.len().div_ceil(32), 0);
        self.origin = range.start;
        self.expected = ((stats.ave_read_depth as usize * 32) / stats.analysis_read_length).max(1);
        // Avoid doubling and copying whole segment arrays in a worker.
        // The cap bounds speculative allocations, never the input size.
        let bases =
            (range.len() as f64 * stats.ave_read_depth * 1.25).min((512u32 << 20) as f64) as usize;
        let records = bases
            .div_ceil(stats.analysis_read_length)
            .min((256 << 20) / size_of::<ReadInfo>());
        self.reads.reset(records);
        self.gapped_reads.clear();
        self.cigar.clear();
        self.store.reset(&genome[range.clone()], range.start, bases);
    }

    /// Fetch paired-read flanks as well as the core block. Count depth
    /// and collect new signals only inside the core. The extra reads
    /// remain available for assembly and genotyping on both boundaries.
    pub fn load(
        &mut self,
        input: &mut bam::IndexedReader,
        chromosome: &Chromosome,
        range: Range<usize>,
        genome: &[u8],
        stats: &Stats,
        index: &repeats::Index,
    ) -> Result<()> {
        ensure!(
            !range.is_empty() && range.end <= genome.len(),
            "invalid short-read block {range:?} for reference of {} bases",
            genome.len()
        );
        let tid = chromosome.tid;
        self.reset(tid, &range, genome, stats);
        let mut scan = Scan::default();
        let margin = stats.max_insert.max(1200);
        input.fetch((
            tid,
            range.start.saturating_sub(margin) as i64,
            (range.end + margin).min(genome.len()) as i64,
        ))?;
        let mut rec = bam::Record::new();
        while let Some(next) = input.read(&mut rec) {
            next.context("decode short-read alignment")?;
            scan.push(self, &range, &rec, stats, genome)?;
        }
        let Scan {
            total,
            shared,
            patched,
            high_quality,
            signals,
            ..
        } = scan;
        self.depth = total as f64 * stats.analysis_read_length as f64 / range.len() as f64;
        self.pairs = signals.cluster(stats, self.depth);
        let mut vntrs = index
            .search(chromosome.reference_id, range.start, range.end - 1)
            .iter()
            .map(|r| Pair::repeat(tid, r.start, index.window))
            .collect();
        combine_duplicates(&mut vntrs);
        self.pairs.extend(vntrs);
        let mut v = std::mem::take(&mut self.pairs);
        v.retain(|p| {
            !matches!(p.kind, Kind::Split | Kind::Del | Kind::Repeat)
                || (p.a.hi >= range.start
                    && p.b.hi >= range.start
                    && p.a.lo < range.end
                    && p.b.lo < range.end
                    && self.normal_depth(p.a)
                    && self.normal_depth(p.b))
        });
        self.pairs = v;
        tracing::debug!(
            total,
            shared,
            patched,
            high_quality,
            depth = self.depth,
            signals = self.signal_ids.len(),
            unmapped = self.unmapped.len(),
            trans = self.trans.len(),
            clusters = self.pairs.len(),
            "short-read segment"
        );
        Ok(())
    }
}

impl Scan {
    /// Count secondary/supplementary alignments for coverage before
    /// discarding them. Retain only primary records for read support.
    fn push(
        &mut self,
        data: &mut Segment,
        range: &Range<usize>,
        rec: &bam::Record,
        stats: &Stats,
        genome: &[u8],
    ) -> Result<()> {
        let tid = data.tid;
        if rec.is_duplicate() || rec.pos() < 0 {
            return Ok(());
        }
        let pos = rec.pos() as usize;
        let cigar = rec.raw_cigar();
        let io::CigarSummary {
            span,
            gaps,
            left,
            right,
        } = io::alignment_summary(rec)?;
        let end = pos + span.max(1);
        let inside = pos < range.end && end > range.start;
        if inside {
            self.total += 1;
            if pos >= range.start {
                data.coverage[(pos - range.start) >> 5] += 1;
            }
        }
        if rec.is_secondary() || rec.is_supplementary() || rec.seq_len() == 0 {
            return Ok(());
        }
        let id = data.reads.len();
        let nm = gaps.max(integer(rec, b"NM").unwrap_or(0).max(0) as usize);
        let mate_tid = if rec.mpos() < 0 || rec.is_mate_unmapped() {
            -1
        } else {
            rec.mtid()
        };
        let (offset, encoding) = data.store.push(
            pos,
            nm <= reference::PATCH_LIMIT && left + right + gaps == 0,
            io::aligned_seq(rec, genome, 0, &mut self.packed)?,
            rec.qual(),
        );
        self.shared += usize::from(encoding.shared());
        self.patched += usize::from(encoding.patched());
        self.high_quality += usize::from(encoding.high);
        let r = ReadInfo {
            pos,
            end,
            layout: super::layout::Geometry {
                mate_tid,
                mate_pos: rec.mpos().max(0) as usize,
                insert: rec.insert_size(),
                len: u32::try_from(rec.seq_len()).context("read length exceeds BAM limits")?,
                // Each clip length comes from a 28-bit CIGAR field.
                left: left as u32,
                right: right as u32,
            }
            .into(),
            flags: rec.flags(),
            mapq: rec.mapq(),
            offset,
            encoding,
            reference_score: Default::default(),
        };
        // Gap support requires MAPQ >= 20 and a literal I or D. The
        // gap length itself is a lower bound for max(NM, sum(I+D)),
        // so 'nm' need not be retained for the later length check.
        if gaps > 0 && !r.unmapped() && r.mapq >= 20 {
            let start = data.cigar.len();
            data.cigar.extend_from_slice(cigar);
            data.gapped_reads.push((id, start..data.cigar.len()));
        }
        if inside {
            self.observe(data, rec, &r, nm, stats, genome);
        }
        ensure!(
            data.reads.last().is_none_or(|v| v.pos <= pos),
            "input is not coordinate sorted at {tid}:{pos}"
        );
        data.reads.push(r);
        Ok(())
    }

    /// Decode bases only for candidate signals. A confident mate within
    /// 20 kb can qualify a mapped read with low mapping quality.
    fn observe(
        &mut self,
        data: &mut Segment,
        rec: &bam::Record,
        r: &ReadInfo,
        nm: usize,
        stats: &Stats,
        genome: &[u8],
    ) {
        let id = data.reads.len();
        if r.unmapped() {
            data.decode(r, &mut self.bases);
            if filter::compact(&self.bases) {
                data.unmapped.push(id);
            }
            return;
        }
        if r.mapq < 20
            && !(rec.mtid() == rec.tid()
                && r.insert().unsigned_abs() < 20_000
                && integer(rec, b"MQ").unwrap_or(0) >= 20)
        {
            return;
        }
        let (tid, pos) = (data.tid, r.pos);
        let clipped = r.left() + r.right() > 0;
        if clipped || nm >= 2 {
            data.decode(r, &mut self.bases);
            let qual = rec.qual();
            if filter::passes(r, &self.bases, qual) {
                data.signal_ids.push(id);
                if r.left() > 0 {
                    self.signals.clip(tid, pos, false, r.mapq);
                }
                if r.right() > 0 {
                    self.signals.clip(tid, pos + r.middle(), true, r.mapq);
                }
                if !clipped
                    && nm >= 3
                    && filter::independent(r, rec.raw_cigar(), &self.bases, qual, genome)
                {
                    self.signals.mismatches(tid, pos, r.mapq);
                }
            }
        }
        self.signals.discordant(rec, r.middle(), stats);
        if let Some((t, p)) = r.mate()
            && (t != tid || p.abs_diff(pos) > 200_000)
        {
            data.trans.push(id);
        }
    }
}
