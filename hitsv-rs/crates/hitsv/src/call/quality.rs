//! Classify a finished allele before deduplication and VCF output.
//! Never recalculate GT or overwrite support to express low confidence.
use super::variant::{Genotype, Support, Variant, VariantKind};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Filter {
    Pass,
    DiscordantPairs,
    LowQuality,
    ReferenceExcess,
}

impl Filter {
    pub(super) fn label(self) -> &'static str {
        match self {
            Self::Pass => "PASS",
            Self::DiscordantPairs => "DR_not_support",
            Self::LowQuality => "LOW_QUAL",
            Self::ReferenceExcess => "SR_Imbalance",
        }
    }
}

/// Under a balanced diploid sampling model, the variance of REF - ALT
/// equals the number of informative observations. Require at least four
/// standard deviations and a twofold skew. Paired ends may be correlated,
/// so this heuristic should not be interpreted as a calibrated p-value.
///
/// Preserve independent deletion rescues and VNTR fallback genotypes.
/// Their ALT evidence is not described by the per-read balance alone.
fn excess(s: Support) -> bool {
    let r = s.reference as u128;
    let a = s.alternate as u128;
    a >= 2
        && r >= 2 * a
        && r <= 3 * a
        && s.unknown as u128 <= 3 * (a + r)
        && (r - a).pow(2) >= 16 * (r + a)
}

impl Variant {
    pub(crate) fn filter_label(&self) -> &'static str {
        self.filter().label()
    }

    pub(super) fn filter(&self) -> Filter {
        if self.length().unsigned_abs() < 50 {
            return Filter::Pass;
        }
        if !self.dr_pass {
            return Filter::DiscordantPairs;
        }
        if self.vntr.is_some_and(|(q, _)| q <= 10) {
            return Filter::LowQuality;
        }
        // A comparison to REF alone cannot test a second alternate
        // haplotype. Hybrid and phased competitors have independent votes.
        if matches!(self.kind, VariantKind::Ins | VariantKind::Del)
            && self.long.is_none()
            && self.competition.is_none()
            && self.gt == Genotype::Het
            && self.short.is_some_and(excess)
        {
            return Filter::ReferenceExcess;
        }
        Filter::Pass
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call::variant::Competition;

    fn votes(reference: usize, alternate: usize) -> Support {
        Support {
            reference,
            alternate,
            unknown: 0,
        }
    }

    #[test]
    fn reference_skew_needs_enough_informative_observations() {
        assert!(!excess(votes(9, 3)));
        assert!(!excess(votes(47, 16)));
        assert!(excess(votes(48, 16)));
        assert!(!excess(votes(49, 16))); // outside the SRS heterozygote rule
        assert!(excess(votes(96, 48))); // exactly 2:1 and four deviations
        assert!(!excess(votes(190, 100)));
        assert!(!excess(votes(10, 100)));
        assert!(!excess(Support {
            unknown: 193,
            ..votes(48, 16)
        }));
        assert!(excess(votes(usize::MAX, usize::MAX / 2 - 1)));
    }

    #[test]
    fn independent_votes_and_legacy_filter_precedence() {
        let mut v = Variant::new(100, vec![b'C'; 91], vec![b'C'], (0, 200));
        v.gt = Genotype::Het;
        v.short = Some(votes(60, 21));
        assert_eq!(v.filter(), Filter::ReferenceExcess);
        v.long = Some(votes(2, 2));
        assert_eq!(v.filter(), Filter::Pass);
        v.long = None;
        v.competition = Some(Competition {
            first: true,
            gq: 50,
        });
        assert_eq!(v.filter(), Filter::Pass);
        v.competition = None;
        v.vntr = Some((10, true));
        assert_eq!(v.filter(), Filter::LowQuality);
        v.dr_pass = false;
        assert_eq!(v.filter(), Filter::DiscordantPairs);
        v.reference.truncate(50);
        assert_eq!(v.filter(), Filter::Pass);
    }
}
