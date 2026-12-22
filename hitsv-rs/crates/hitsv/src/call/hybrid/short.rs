//! Reconcile short-read candidates with the full, sorted set of long calls.
//! Selection depends only on breakpoint geometry and long read coverage.
//! The short-read GT is needed for the survivors, or for an explicit audit.
use super::{Genotype, Support, Variant, VariantKind};
use anyhow::Result;

/// Return the number of spanning reference reads for a separate SRS
/// candidate, or None if the existing Hybrid rules exclude it. Both
/// endpoints of a deletion vote, with the original integer average.
fn reference(v: &Variant, long: &[Variant], spanning: impl Fn(usize) -> usize) -> Option<usize> {
    let i = long.partition_point(|l| l.pos + 300 < v.pos);
    if long.get(i).is_some_and(|l| l.pos <= v.pos + 300) {
        return None;
    }
    let pos = v.pos + 1;
    let mut n = spanning(pos);
    let len = v.length();
    if len < 0 {
        n = (n + spanning(pos + len.unsigned_abs() as usize)) / 2;
    }
    (n <= 3 && (n == 0 || v.vntr.is_none())).then_some(n)
}

/// Preserve order and do not allocate another collection of alleles.
/// BND and INV were independently typed by the rearrangement caller.
/// Imported records use their recorded SR/GT through a no-op scorer.
pub(super) fn combine(
    short: &mut Vec<Variant>,
    long: &[Variant],
    spanning: impl Fn(usize) -> usize,
    audit: bool,
    mut score: impl FnMut(&mut Variant) -> Result<()>,
) -> Result<()> {
    debug_assert!(long.is_sorted_by_key(|v| v.pos));
    let mut kept = 0;
    for i in 0..short.len() {
        let v = &mut short[i];
        if !matches!(v.kind, VariantKind::Bnd(_) | VariantKind::Inv) {
            let count = reference(v, long, &spanning);
            if audit || count.is_some() {
                score(v)?;
            }
            let Some(n) = count else { continue };
            v.long = Some(Support {
                reference: n,
                ..Support::default()
            });
            // These reads span the reference interval. They may contradict
            // 1/1, but cannot create an ALT allele rejected by SRS. In
            // particular, preserve 0/0 after the independent pair checks.
            if n > 0 && v.gt == Genotype::Alt {
                v.gt = Genotype::Het;
            }
        }
        short.swap(i, kept);
        kept += 1;
    }
    short.truncate(kept);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn deletion(pos: usize) -> Variant {
        Variant::new(pos, vec![b'C'; 51], vec![b'C'], (pos, pos + 50))
    }

    #[test]
    fn agreement_with_score_first_for_all_spans_and_nearby_long_calls() -> Result<()> {
        for left in 0..=8 {
            for right in 0..=8 {
                for step in [-301, -300, 0, 300, 301] {
                    for repeat in [false, true] {
                        let mut v = deletion(1000);
                        v.vntr = repeat.then_some((30, true));
                        let mut lr = deletion(1000usize.wrapping_add_signed(step));
                        lr.gt = Genotype::Ref;
                        let n = (left + right) / 2;
                        let retained = step.unsigned_abs() > 300 && !(n > 3 || n > 0 && repeat);
                        for audit in [false, true] {
                            let mut batch = vec![v.clone()];
                            let mut scores = 0;
                            combine(
                                &mut batch,
                                std::slice::from_ref(&lr),
                                |p| match p {
                                    1001 => left,
                                    1051 => right,
                                    _ => panic!("invalid breakpoint"),
                                },
                                audit,
                                |v| {
                                    v.gt = Genotype::Alt;
                                    scores += 1;
                                    Ok(())
                                },
                            )?;
                            assert_eq!(scores, usize::from(audit || retained));
                            assert_eq!(batch.len(), usize::from(retained));
                            if retained {
                                assert_eq!(batch[0].long.unwrap().reference, n);
                                assert_eq!(
                                    batch[0].gt,
                                    if n > 0 { Genotype::Het } else { Genotype::Alt }
                                );
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn reference_coverage_cannot_resurrect_a_rejected_short_call() -> Result<()> {
        for n in 0..=3 {
            for original in [Genotype::Ref, Genotype::Het, Genotype::Alt] {
                let mut batch = vec![deletion(1000)];
                combine(
                    &mut batch,
                    &[],
                    |_| n,
                    false,
                    |v| {
                        v.gt = original;
                        Ok(())
                    },
                )?;
                let v = &batch[0];
                let expected = match (original, n) {
                    (Genotype::Alt, 1..=3) => Genotype::Het,
                    _ => original,
                };
                assert_eq!(v.gt, expected);
                let lr = v.long.unwrap();
                assert_eq!((lr.reference, lr.alternate), (n, 0));
            }
        }
        Ok(())
    }

    #[test]
    fn compact_in_order_keep_independently_typed_rearrangements() -> Result<()> {
        let mut batch: Vec<_> = [1000, 1001, 1002, 1003, 1800].map(deletion).into();
        batch[1].kind = VariantKind::Bnd("TRA");
        batch[3].kind = VariantKind::Inv;
        let mut selected = vec![];
        combine(
            &mut batch,
            &[deletion(1000)],
            |_| 0,
            false,
            |v| {
                selected.push(v.pos);
                Ok(())
            },
        )?;
        assert_eq!(selected, [1800]);
        assert_eq!(
            batch.iter().map(|v| v.pos).collect::<Vec<_>>(),
            [1001, 1003, 1800]
        );
        assert!(batch[..2].iter().all(|v| v.long.is_none()));
        Ok(())
    }
}
