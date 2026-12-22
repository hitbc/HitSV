//! Combine evidence in both directions. A short-read region is tested
//! against the full long call set before any reference genotypes are removed.
mod import;
mod polish;
mod reference;
mod short;
use super::{
    Batch, Worker, lrs,
    srs::{genotype, reads::Segment},
    variant::{Genotype, Support, Variant, VariantKind},
};
use crate::cli::Platform;
use anyhow::Result;
pub(super) use import::Imported;
pub(super) use polish::Profile;

fn refine(old: Genotype, lr: Support, sr: Support) -> Genotype {
    if lr.alternate == 1
        && lr.reference >= 1
        && sr.reference > 0
        && sr.reference >= 20 * sr.alternate
    {
        return Genotype::Ref;
    }
    let new = genotype::genotype(sr);
    if lr.reference == 0 && lr.alternate < 4 && new != Genotype::Ref {
        new
    } else {
        old
    }
}

impl Worker<'_> {
    /// Reject conflicting short candidates before genotyping survivors.
    /// For long calls near the low-depth boundary, test independent short
    /// evidence against both alleles without moving either breakpoint.
    pub(super) fn hybrid(
        &mut self,
        batch: &mut Batch,
        short: &Segment,
        long: &lrs::Segment,
    ) -> Result<()> {
        let cfg = self.sample.cfg;
        let short_inputs = self.sample.short_inputs()?;
        let len = short_inputs.stats.analysis_read_length;
        let index = &short_inputs.repeats;
        batch.long.sort_by_key(|v| v.pos);
        // Neither short-read genotyping nor long-read refinement can move
        // a breakpoint. All long candidates (even 0/0) participate here.
        let start = std::time::Instant::now();
        let before = batch.short.len();
        let native = self.sample.imported.is_none();
        let scores = self.aligner.score_reuse();
        short::combine(
            &mut batch.short,
            &batch.long,
            |pos| long.spanning(pos),
            self.aligner.audit.is_some(),
            |v| {
                if native {
                    genotype::call(
                        short,
                        v,
                        &short_inputs.stats,
                        &self.genome,
                        &mut self.aligner,
                    )?;
                }
                Ok(())
            },
        )?;
        let kept = batch.short.len();
        let (requests, hits) = self.aligner.score_reuse();
        tracing::info!(
            before,
            kept,
            native,
            score_requests = requests - scores.0,
            score_hits = hits - scores.1,
            elapsed_ms = start.elapsed().as_millis(),
            "hybrid short-read selection"
        );
        for v in &mut batch.long {
            if v.length().unsigned_abs() < cfg.min_sv_len.get() as u64 {
                continue;
            }
            if cfg.platform == Platform::ErrorProne
                && long.depth < 10.0
                && !index
                    .search(self.chromosome.reference_id, v.pos, v.pos + 10)
                    .is_empty()
            {
                continue;
            }
            let evidence = genotype::support(short, v, &self.genome, len, &mut self.aligner)?;
            let sr = evidence.support;
            let total = sr.reference + sr.alternate + sr.unknown;
            if total == 0 {
                continue;
            }
            v.short = Some(sr);
            if cfg.platform == Platform::ErrorProne && evidence.perfect * 6 <= 5 * total {
                continue;
            }
            if let Some(lr) = v.long {
                v.gt = refine(v.gt, lr, sr);
                // Use the original low-coverage re-genotyping gate. If the
                // long reads show an allele but no second haplotype, exact
                // high-MAPQ bridges of an intact REF junction contradict 1/1.
                if lr.reference == 0
                    && (1..4).contains(&lr.alternate)
                    && v.gt == Genotype::Alt
                    && sr.reference >= 3
                    && reference::supported(v, short, &self.genome, len)
                {
                    tracing::debug!(
                        pos = v.pos + 1,
                        ?lr,
                        ?sr,
                        "intact reference junction supports heterozygous GT"
                    );
                    v.gt = Genotype::Het;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn sparse_long_evidence() {
        let lr = Support {
            alternate: 2,
            ..Default::default()
        };
        let sr = Support {
            reference: 16,
            alternate: 12,
            unknown: 0,
        };
        assert_eq!(refine(Genotype::Alt, lr, sr), Genotype::Het);
        assert_eq!(
            refine(Genotype::Alt, Support { alternate: 4, ..lr }, sr),
            Genotype::Alt
        );
        let singleton = Support {
            reference: 2,
            alternate: 1,
            unknown: 0,
        };
        assert_eq!(
            refine(Genotype::Het, singleton, Support::default()),
            Genotype::Het
        );
        assert_eq!(
            refine(
                Genotype::Het,
                singleton,
                Support {
                    reference: 20,
                    alternate: 1,
                    unknown: 0
                }
            ),
            Genotype::Ref
        );
    }
}
