//! Compare reads near each breakpoint to the original reference and alternate
//! haplotype. Both scores use the same retained read bases.
mod bound;
mod probe;
use super::super::variant::{Contig, Genotype, Support, Variant};
use super::reads::{ReadInfo, Segment};
use crate::{
    alignment::{Aligner, Op},
    stats::Stats,
};
use anyhow::{Context, Result};
use probe::Probe;

/// Upstream getGT_from_support_read. A single alternate read never
/// establishes a variant. More than three unassigned reads per informative
/// read invalidates the comparison before testing the 4:1 ALT ratio.
pub fn genotype(s: Support) -> Genotype {
    if s.alternate < 2
        || s.alternate * 3 < s.reference
        || (s.alternate + s.reference) * 3 < s.unknown
    {
        Genotype::Ref
    } else if s.alternate > s.reference * 4 {
        Genotype::Alt
    } else {
        Genotype::Het
    }
}

/// Project contig base zero onto the two sides of the focal gap.
/// The length shift follows the reconstructed allele. A read-placement
/// estimate (FORMAT/SL) may differ by even a single base, which is
/// enough to change votes from the right side of the junction.
fn origins(c: &Contig, v: &Variant) -> [i64; 2] {
    let mut t = c.start;
    let mut q = 0;
    let mut best = (usize::MAX, c.start as i64);
    for &run in &c.path.0 {
        if matches!(run.op, Op::Ins | Op::Del) {
            let distance = t.abs_diff(v.pos + 1);
            if distance < best.0 {
                best = (distance, t as i64 - q as i64);
            }
        }
        t += run.target();
        q += run.query();
    }
    [best.1, best.1 - v.length()]
}

#[derive(Default, Debug)]
pub struct Evidence {
    pub support: Support,
    pub perfect: usize,
}

/// One read can vote once per flank for separated breakpoints, but only
/// once for a merged interval. Keep the search and the overlap tests in
/// one place, including when counting remaining votes at high depth.
fn projections(
    seg: &Segment,
    p: usize,
    end: usize,
    len: usize,
) -> impl Iterator<Item = (&ReadInfo, [bool; 2])> {
    let merged = p + len >= end.saturating_sub(10);
    let over = len * 3 / 10;
    (0..if merged { 1 } else { 2 }).flat_map(move |side| {
        let bp = if side == 0 { p } else { end };
        let lo = bp.saturating_sub(10);
        let hi = if merged { end + len } else { bp + len };
        seg.overlap(lo..hi + 1).filter_map(move |r| {
            let start = r.start();
            let right = start + len;
            let sides = [
                side == 0 && start + over < p && right > p,
                (side == 1 || merged) && start <= end && right > end + over,
            ];
            (sides[0] || sides[1]).then_some((r, sides))
        })
    })
}

/// Even if every remaining projection votes ALT, can the call only be
/// 0/0? For VNTR, also exclude its independent assembly fallback under the
/// opposite extreme (every remaining projection unassigned).
fn certain_reference(s: Support, remaining: usize, repeat: bool) -> bool {
    let optimistic = Support {
        alternate: s.alternate + remaining,
        ..s
    };
    genotype(optimistic) == Genotype::Ref
        && (!repeat || 3 * (s.alternate + s.reference) >= s.unknown + remaining)
}

/// None means the result was proven to be an unreported 0/0. Never
/// return partial coverage counts, even for a proven reference genotype.
fn votes(
    seg: &Segment,
    v: &Variant,
    genome: &[u8],
    read_len: usize,
    aligner: &mut Aligner,
    discard_ref: bool,
) -> Result<Option<Evidence>> {
    let mut evidence = Evidence::default();
    let (mut bases, mut levels) = (Vec::new(), Vec::new());
    let Some(c) = v.contig.as_ref() else {
        return Ok(Some(evidence));
    };
    let orig = origins(c, v);
    let p = v.pos + 1;
    let end = p + v.reference.len();
    let eligible = || projections(seg, p, end, read_len);
    let mut total = None;
    for (i, (r, sides)) in eligible().enumerate() {
        // Only spend a second metadata scan on high-coverage candidates.
        // The stride controls cost, not the decision boundary.
        if discard_ref && i != 0 && i.is_multiple_of(256) {
            let remaining = *total.get_or_insert_with(|| eligible().count()) - i;
            if certain_reference(evidence.support, remaining, v.vntr.is_some()) {
                tracing::debug!(
                    pos = p,
                    evaluated = i,
                    remaining,
                    "reference genotype established"
                );
                return Ok(None);
            }
        }
        seg.decode(r, &mut bases);
        seg.levels(r, &mut levels);
        let probe = Probe::new(r, &bases, &levels);
        probe.evaluate(aligner, genome, &c.bases, orig, sides, &mut evidence)?;
    }
    Ok(Some(evidence))
}

/// Long-read candidates and audits always request the complete counts.
pub fn support(
    seg: &Segment,
    v: &Variant,
    genome: &[u8],
    read_len: usize,
    aligner: &mut Aligner,
) -> Result<Evidence> {
    votes(seg, v, genome, read_len, aligner, false)?.context("missing full short-read evidence")
}

/// NovaSVRst.hpp uses its M2 spanning-pair test only to validate an
/// existing non-reference VNTR genotype. A long deletion with initial
/// GT 0/0 uses the ordinary insert-size windows, even inside a repeat.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PairTest {
    ValidateRepeat,
    Validate,
    Rescue,
}

impl PairTest {
    fn select(gt: Genotype, vntr: bool, len: i64) -> Option<Self> {
        match (gt, vntr) {
            (Genotype::Ref, _) => (len < -700).then_some(Self::Rescue),
            (_, true) if len < -100 => Some(Self::ValidateRepeat),
            (_, false) if len < -400 => Some(Self::Validate),
            _ => None,
        }
    }

    fn genotype(self, alternate: usize, reference: usize) -> Genotype {
        // With no informative pairs both ratios would trivially pass.
        // Preserve the integer dosage on rescue, even when it is 2.
        if alternate == 0
            || alternate * 3 < reference
            || (self == Self::ValidateRepeat && alternate * 3 == reference)
        {
            Genotype::Ref
        } else if alternate >= reference * 2 {
            Genotype::Alt
        } else {
            Genotype::Het
        }
    }
}

fn deletion_evidence(seg: &Segment, v: &Variant, stats: &Stats, test: PairTest) -> Genotype {
    let n = stats.analysis_read_length;
    let max = stats.max_insert;
    let p = v.pos + 1;
    let end = p + v.reference.len();
    let left = p.saturating_sub(max.saturating_sub(n))..=p;
    let width = max.saturating_sub(n * 2);
    let mut alt = 0;
    let mut reference = 0;
    for r in seg.overlap(p.saturating_sub(max)..p + n) {
        if !(1..=1_000_000).contains(&r.insert()) {
            continue;
        }
        let Some((tid, m)) = r.mate() else { continue };
        if tid != seg.tid {
            continue;
        }
        if test == PairTest::ValidateRepeat {
            if r.end.saturating_sub(5) < p && m > p {
                if m > end { alt += 1 } else { reference += 1 }
            }
        } else if left.contains(&(r.pos + r.len())) {
            alt += usize::from((end..=end + width).contains(&m));
            reference += usize::from((p..=p + width).contains(&m));
        }
    }
    tracing::trace!(pos = p, ?test, alt, reference, "deletion pair support");
    test.genotype(alt, reference)
}

pub fn call(
    seg: &Segment,
    v: &mut Variant,
    stats: &Stats,
    genome: &[u8],
    aligner: &mut Aligner,
) -> Result<()> {
    let s = support(seg, v, genome, stats.analysis_read_length, aligner)?.support;
    finish(seg, v, stats, genome, s);
    Ok(())
}

/// Pure SRS drops 0/0 and does not use its counters to resolve competitors.
/// Hybrid retains full SR counts. Alu and long deletions use modified
/// counts or a separate rescue. Keep those paths and all audits exhaustive.
pub(super) fn standalone(
    seg: &Segment,
    v: &mut Variant,
    stats: &Stats,
    genome: &[u8],
    aligner: &mut Aligner,
) -> Result<()> {
    let discard_ref = aligner.audit.is_none()
        && !v.force_alu
        && v.length() >= -700
        && !tracing::enabled!(tracing::Level::TRACE);
    if let Some(evidence) = votes(
        seg,
        v,
        genome,
        stats.analysis_read_length,
        aligner,
        discard_ref,
    )? {
        finish(seg, v, stats, genome, evidence.support);
    } else {
        v.gt = Genotype::Ref;
        v.short = None;
    }
    Ok(())
}

/// Apply the short-read vote, VNTR fallback and deletion-pair checks
/// in order. A failed pair test can flag a call, reject a repeat, or
/// leave a provisional reference genotype without rescue.
fn finish(seg: &Segment, v: &mut Variant, stats: &Stats, genome: &[u8], mut s: Support) {
    let n = stats.analysis_read_length;
    if v.force_alu {
        s.reference /= 2;
    }
    let mut gt = genotype(s);
    if v.vntr.is_some() && (s.alternate + s.reference) * 3 < s.unknown {
        gt = v.gt;
    }
    let len = v.length();
    if len < -50_000 {
        gt = Genotype::Ref;
    } else if let Some(test) = PairTest::select(gt, v.vntr.is_some(), len) {
        let dr = deletion_evidence(seg, v, stats, test);
        if test == PairTest::Rescue {
            gt = dr;
        } else if dr == Genotype::Ref {
            v.dr_pass = false;
            if test == PairTest::ValidateRepeat {
                gt = Genotype::Ref;
            }
        }
    }
    if gt != Genotype::Ref && len < -1000 {
        let begin = v.pos + 1 + n;
        let end = (v.pos + 1 + len.unsigned_abs() as usize).saturating_sub(n);
        if end > begin {
            let count = seg.overlap(begin..end).filter(|r| r.mapq >= 5).count();
            let depth = (count * n) as f64 / (end - begin + 1) as f64;
            if seg.depth > 0. && depth > seg.depth * 0.9 {
                gt = Genotype::Ref;
            }
        }
    }
    tracing::trace!(pos = v.pos + 1, len, ?gt, ?s, "short-read genotype");
    v.short = Some(s);
    v.gt = gt;
    super::alleles::check_deletion(v, seg, genome, stats);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reference_proof_never_hides_an_allele_or_a_repeat_fallback() {
        let mut strict = 0;
        for reference in 0..=15 {
            for alternate in 0..=6 {
                for unknown in 0..=24 {
                    let evidence = Support {
                        reference,
                        alternate,
                        unknown,
                    };
                    for remaining in 1..=9 {
                        for repeat in [false, true] {
                            if !certain_reference(evidence, remaining, repeat) {
                                continue;
                            }
                            strict += 1;
                            for r in 0..=remaining {
                                for a in 0..=remaining - r {
                                    let final_counts = Support {
                                        reference: reference + r,
                                        alternate: alternate + a,
                                        unknown: unknown + remaining - r - a,
                                    };
                                    assert_eq!(genotype(final_counts), Genotype::Ref);
                                    assert!(
                                        !repeat
                                            || 3 * (final_counts.reference
                                                + final_counts.alternate)
                                                >= final_counts.unknown
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(strict > 1000);
    }

    #[test]
    fn right_projection_follows_the_written_allele() {
        let mut path = crate::alignment::Path::default();
        path.push(Op::Match, 40);
        path.push(Op::Ins, 71);
        path.push(Op::Match, 40);
        let c = Contig {
            start: 200,
            bases: vec![b'A'; 151],
            path,
        };
        let mut v = Variant::new(239, vec![b'A'], vec![b'A'; 72], (200, 280));
        v.imprecise = true;
        v.suggested = 70;
        assert_eq!(origins(&c, &v), [200, 129]);
    }

    #[test]
    fn repeat_validation_and_rescue_have_different_pair_windows() {
        use Genotype::{Alt, Het, Ref};
        use PairTest::{Rescue, Validate, ValidateRepeat};
        for vntr in [false, true] {
            assert_eq!(PairTest::select(Ref, vntr, -700), None);
            assert_eq!(PairTest::select(Ref, vntr, -701), Some(Rescue));
        }
        for gt in [Het, Alt] {
            assert_eq!(PairTest::select(gt, true, -100), None);
            assert_eq!(PairTest::select(gt, true, -101), Some(ValidateRepeat));
            assert_eq!(PairTest::select(gt, false, -400), None);
            assert_eq!(PairTest::select(gt, false, -401), Some(Validate));
        }
        assert_eq!(Rescue.genotype(0, 0), Ref);
        assert_eq!(Rescue.genotype(2, 1), Alt);
        assert_eq!(Rescue.genotype(1, 3), Het);
        assert_eq!(ValidateRepeat.genotype(1, 3), Ref);
        assert_eq!(ValidateRepeat.genotype(1, 2), Het);
    }
    #[test]
    fn support_boundaries_are_strict() {
        for (a, r, u, gt) in [
            (1, 0, 0, Genotype::Ref),
            (2, 0, 0, Genotype::Alt),
            (4, 1, 0, Genotype::Het),
            (2, 6, 0, Genotype::Het),
            (2, 7, 0, Genotype::Ref),
            (5, 1, 19, Genotype::Ref),
        ] {
            assert_eq!(
                genotype(Support {
                    alternate: a,
                    reference: r,
                    unknown: u
                }),
                gt
            );
        }
    }
}
