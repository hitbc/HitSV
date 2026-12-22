//! Short-read and hybrid calling in a chromosome worker.
mod alleles;
mod candidate;
mod coverage;
mod cycles;
mod discovery;
mod gaps;
pub(super) mod genotype;
mod greedy;
mod insert;
mod mates;
pub(super) mod reads;
mod rearrange;
mod signal;
mod vntr;

use super::{Batch, Worker};
use anyhow::{Context, Result};
use signal::Kind;
use std::{
    ops::Range,
    time::{Duration, Instant},
};

impl Worker<'_> {
    pub(super) fn load_short(
        &mut self,
        block: Range<usize>,
        dst: &mut reads::Segment,
    ) -> Result<()> {
        let short = self.sample.short_inputs()?;
        dst.load(
            self.readers.short.as_mut().context("no short reads")?,
            self.chromosome,
            block,
            &self.genome,
            &short.stats,
            &short.repeats,
        )
    }

    /// Gather CIGAR gaps and assembled candidates before calling genotypes.
    /// Reconcile competing short-read alleles only in SRS mode. Hybrid
    /// resolves those candidates together with long-read evidence later.
    pub(super) fn call_short(
        &mut self,
        block: Range<usize>,
        seg: &reads::Segment,
        long: Option<&super::lrs::Segment>,
        batch: &mut Batch,
    ) -> Result<()> {
        let cfg = self.sample.cfg;
        let stats = &self.sample.short_inputs()?.stats;
        let read_len = stats.analysis_read_length;
        let start = Instant::now();
        batch.short = gaps::supported(
            seg,
            block.clone(),
            cfg.min_sv_len.get(),
            &self.genome,
            read_len,
        );
        let gaps = start.elapsed();
        let remote = mates::Mates::load(
            seg,
            self.readers.short.as_mut().context("short reads")?,
            self.readers.trans.as_mut(),
            &self.sample.targets,
            read_len,
        )?;
        let mates = start.elapsed();
        let mut assembly = Duration::ZERO;
        let mut repeat = Duration::ZERO;
        let mut peak = Duration::ZERO;
        let mut peak_start = None;
        for &pair in &seg.pairs {
            if !matches!(pair.kind, Kind::Split | Kind::Del | Kind::Repeat) {
                continue;
            }
            let region = candidate::Region {
                cfg,
                genome: &self.genome,
                pair,
                read_len,
            };
            let begin = Instant::now();
            if pair.kind == Kind::Repeat {
                batch
                    .short
                    .extend(vntr::call(&region, seg, long, &mut self.aligner)?);
                repeat += begin.elapsed();
                continue;
            }
            let Some(found) =
                region.assemble_local(seg, &remote, &self.sample.targets, &mut self.aligner)?
            else {
                continue;
            };
            assembly += found.greedy_time;
            batch.short.extend(found.calls);
            if found.revisit_repeat {
                let then = Instant::now();
                batch
                    .short
                    .extend(vntr::call(&region, seg, long, &mut self.aligner)?);
                repeat += then.elapsed();
            }
            let time = begin.elapsed();
            if time > peak {
                peak = time;
                peak_start = Some(pair.a.lo);
            }
        }
        let assembled = start.elapsed();
        let scores = self.aligner.score_reuse();
        let alternatives = candidate::dedup(&mut batch.short);
        // In Hybrid, keep all candidates visible to the inversion overlap
        // test. It only examines position and length, never short-read GT.
        // The Hybrid stage will genotype survivors of the long-read veto.
        if long.is_none() {
            for v in &mut batch.short {
                genotype::standalone(seg, v, stats, &self.genome, &mut self.aligner)?;
            }
        }
        let supported = start.elapsed();
        if long.is_none() {
            alleles::resolve(
                &mut batch.short,
                alternatives,
                seg,
                &self.genome,
                stats,
                &mut self.aligner,
            )?;
        }
        let genotyped = start.elapsed();
        let (requests, hits) = self.aligner.score_reuse();
        let lo = block.start;
        rearrange::call(
            seg,
            stats,
            &self.genome,
            &self.sample.targets,
            block,
            &mut self.aligner,
            &mut batch.short,
        )?;
        let elapsed = start.elapsed();
        tracing::info!(
            lo,
            reads = seg.len(),
            clusters = seg.pairs.len(),
            gap_ms = gaps.as_millis(),
            mate_ms = (mates - gaps).as_millis(),
            greedy_ms = assembly.as_millis(),
            repeat_ms = repeat.as_millis(),
            other_ms = ((assembled - mates).saturating_sub(assembly + repeat)).as_millis(),
            peak_cluster_ms = peak.as_millis(),
            peak_start,
            genotype_ms = (genotyped - assembled).as_millis(),
            resolve_ms = (genotyped - supported).as_millis(),
            score_requests = requests - scores.0,
            score_hits = hits - scores.1,
            candidates = batch.short.len(),
            rearrange_ms = (elapsed - genotyped).as_millis(),
            elapsed_ms = elapsed.as_millis(),
            "short-read stages"
        );
        Ok(())
    }
}
