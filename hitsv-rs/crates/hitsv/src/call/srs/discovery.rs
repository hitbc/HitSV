//! Discover local short-read candidates in one split-read or deletion
//! cluster. Genotyping and merging across clusters happen at block level.
use super::{
    candidate::{self, Region, Source},
    greedy, insert,
    mates::Mates,
    reads::Segment,
    signal::Kind,
};
use crate::{
    alignment::Aligner,
    call::{input::Targets, variant::Variant},
};
use anyhow::Result;
use std::time::{Duration, Instant};

pub(super) struct LocalCalls {
    pub calls: Vec<Variant>,
    pub revisit_repeat: bool,
    pub greedy_time: Duration,
}

impl Region<'_> {
    /// Assemble a breakpoint pair. A split cluster with a cycle or
    /// conflicting length evidence may also require the VNTR assembler.
    pub(super) fn assemble_local(
        &self,
        seg: &Segment,
        remote: &Mates,
        targets: &Targets,
        aligner: &mut Aligner,
    ) -> Result<Option<LocalCalls>> {
        let begin = Instant::now();
        let pair = self.pair;
        let (a, b) = pair.read_starts(self.read_len);
        let mut reads = seg.assemble_reads(a, b);
        remote.extend(&mut reads, a, b);
        if reads.len() < 3 {
            return Ok(None);
        }
        let (mut assemblies, mut repeated) =
            greedy::assemble(&reads, if pair.kind == Kind::Del { 10 } else { 5 });
        let greedy_time = begin.elapsed();
        tracing::trace!(
            ?pair,
            fragments = reads.len(),
            contigs = assemblies.len(),
            repeated,
            "short-read assembly"
        );
        let mut found = vec![];
        for c in &assemblies {
            found.extend(self.realign(c, &reads, aligner, &mut repeated, Source::Local)?);
        }
        // A tail join can improve an existing local candidate. Try
        // donor alignment and the Alu consensus only while no candidate
        // exists. Filtering must follow all these attempts.
        if pair.kind == Kind::Split {
            let lo = pair.a.lo.min(self.genome.len());
            let hi = pair.b.hi.min(self.genome.len()).max(lo);
            if let Some(joined) = insert::poly_tail(&assemblies, &self.genome[lo..hi]) {
                found.extend(self.realign(
                    &joined,
                    &reads,
                    aligner,
                    &mut repeated,
                    Source::Tail(seg),
                )?);
                // The poly-A/T join can supply one (incomplete) flank
                // for the following source-based reconstruction.
                assemblies.push(joined);
            }
            if found.is_empty()
                && let Some(joined) =
                    insert::remote(&assemblies, &reads, targets, self.cfg.preset, aligner)?
            {
                found.extend(self.realign(
                    &joined,
                    &reads,
                    aligner,
                    &mut repeated,
                    Source::Remote,
                )?);
            }
            if found.is_empty()
                && let Some(alu) = insert::alu(self, &assemblies, &reads, aligner)?
            {
                found.push(alu);
            }
        }
        candidate::filter(&mut found, self.cfg.min_sv_len.get());

        Ok(Some(LocalCalls {
            calls: found,
            revisit_repeat: repeated && pair.kind == Kind::Split,
            greedy_time,
        }))
    }
}
