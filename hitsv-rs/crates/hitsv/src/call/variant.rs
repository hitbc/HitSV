//! Calls stay in reference coordinates until the final VCF write.
//! A contig is shared by all the alleles it supports.
use crate::alignment::Path;
use hitsv_annotation::Candidate;
use std::{fmt, sync::Arc};

/// FORMAT/LR or FORMAT/SR, in the order REF, ALT, unassigned.
/// For a selected long-read haplotype REF initially counts support
/// for the opposing path. Identical alleles are reconciled later.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Support {
    pub reference: usize,
    pub alternate: usize,
    pub unknown: usize,
}

impl Support {
    /// HitSV's diploid long-read rule uses a strict 6:1 support ratio.
    /// The 6:1 boundary remains heterozygous. A lone ALT vote with no
    /// opposing reads is also insufficient for a homozygous call.
    pub fn long_genotype(self) -> Genotype {
        if self.reference > self.alternate * 6 {
            Genotype::Ref
        } else if self.alternate > self.reference * 6 && self.alternate > 1 {
            Genotype::Alt
        } else {
            Genotype::Het
        }
    }

    /// Compute QUAL against the reference model and GQ against the best
    /// competing genotype. Keep the original floors, the 500 ceiling and
    /// the separate penalty for a large number of unassigned reads.
    pub fn quality(self, gt: Genotype, imprecise: bool) -> (i32, i32) {
        // SV_core_LRS.cpp get_SV_quality_score_core. Phasing changes only
        // the GT separator and orientation, never the likelihood index.
        let rr = -5.0 * self.alternate as f32 - 5.3;
        let aa = -5.0 * self.reference as f32;
        let ra = -0.3 * (self.reference + self.alternate) as f32 - 5.0;
        let mut qual = (10.0 * (ra.max(aa) - rr)).max(20.0);
        if self.unknown * 10 > self.alternate && qual > 100.0 {
            qual /= 10.0;
        }
        let gq = 10.0
            * match gt {
                Genotype::Ref => rr - aa.max(ra),
                Genotype::Het => ra - rr.max(aa),
                Genotype::Alt => aa - rr.max(ra),
            };
        (
            if imprecise {
                20
            } else {
                qual.min(500.0) as i32
            },
            gq.clamp(20.0, 500.0) as i32,
        )
    }
}

impl fmt::Display for Support {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{},{},{}", self.reference, self.alternate, self.unknown)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Genotype {
    Ref,
    Het,
    Alt,
}

impl Genotype {
    /// Preserve the orientation of phased heterozygotes. Some(true)
    /// places the ALT allele second. None uses the unphased separator.
    pub fn text(self, phase: Option<bool>) -> &'static str {
        match (self, phase) {
            (Self::Ref, None) => "0/0",
            (Self::Ref, Some(_)) => "0|0",
            (Self::Het, None) => "0/1",
            (Self::Het, Some(true)) => "0|1",
            (Self::Het, Some(false)) => "1|0",
            (Self::Alt, None) => "1/1",
            (Self::Alt, Some(_)) => "1|1",
        }
    }
}

/// One local assembly with its alignment to the current chromosome.
/// Each extracted allele shares this path for voting and annotation.
#[derive(Debug)]
pub struct Contig {
    pub start: usize,
    pub bases: Vec<u8>,
    pub path: Path,
}

/// The five FORMAT/IF fields before the chromosome's region offset.
/// Haplotype and event indices are zero based. The count refers to all
/// extracted events on this path, including subsequent filter losses.
#[derive(Debug, Clone, Copy)]
pub struct Local {
    pub region: usize,
    pub hap: usize,
    pub ploidy: usize,
    pub index: usize,
    pub count: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VariantKind {
    Ins,
    Del,
    Indel,
    Snp,
    Inv,
    Bnd(&'static str),
}
impl VariantKind {
    pub fn name(self) -> &'static str {
        match self {
            Self::Ins => "INS",
            Self::Del => "DEL",
            Self::Indel => "INDEL",
            Self::Snp => "SNP",
            Self::Inv => "INV",
            Self::Bnd(_) => "BND",
        }
    }
}
/// Local orientation and confidence from a contest between short
/// alleles. Both override the defaults for a single independent call.
#[derive(Debug, Clone, Copy)]
pub struct Competition {
    pub first: bool,
    pub gq: i32,
}

#[derive(Debug, Clone)]
pub struct Variant {
    /// Zero-based index of the first REF base, including a left anchor for gaps.
    pub pos: usize,
    pub reference: Vec<u8>,
    pub alternate: Vec<u8>,
    pub kind: VariantKind,
    /// Source interval for INFO/SIGNAL_REGION, independent of the final POS.
    pub signal: (usize, usize),
    pub contig: Option<Arc<Contig>>,
    pub local: Option<Local>,
    pub gt: Genotype,
    pub competition: Option<Competition>,
    /// Start of this call's source batch before coordinate ordering.
    pub phase_offset: usize,
    /// None means no evidence was collected. Zero is an observed count.
    pub long: Option<Support>,
    pub short: Option<Support>,
    /// Length independently proposed by read placements (FORMAT/SL).
    /// With a symbolic allele this is also the only available length.
    pub suggested: i64,
    /// Uncertainty in reconstruction, independent of the length of an
    /// explicit ALT. This flag controls annotation eligibility and QUAL.
    pub imprecise: bool,
    /// Pair support filter for short-read deletion candidates.
    pub dr_pass: bool,
    /// Use the Alu rescue rule during short-read genotype assignment.
    pub force_alu: bool,
    /// VNTR caller quality and depth pass flag.
    pub vntr: Option<(i32, bool)>,
    /// Post-call INFO label. Excluded from all selection and scoring.
    pub candidate: Option<Candidate>,
}

impl Variant {
    /// Initialize a literal allele in zero-based reference coordinates.
    /// The 10 bp reporting category is independent of the user's minimum
    /// SV length. Rearrangements set their own type and placement estimate.
    pub fn new(pos: usize, reference: Vec<u8>, alternate: Vec<u8>, signal: (usize, usize)) -> Self {
        let delta = alternate.len() as i64 - reference.len() as i64;
        Self {
            pos,
            reference,
            alternate,
            kind: match delta {
                0 => VariantKind::Snp,
                10.. => VariantKind::Ins,
                ..=-10 => VariantKind::Del,
                _ => VariantKind::Indel,
            },
            signal,
            contig: None,
            local: None,
            gt: Genotype::Ref,
            competition: None,
            phase_offset: 0,
            long: None,
            short: None,
            suggested: delta,
            imprecise: false,
            dr_pass: true,
            force_alu: false,
            vntr: None,
            candidate: None,
        }
    }
    /// NovaSVRst.hpp keeps SVLEN and the placement estimate separate.
    /// A joined contig can be imprecise even when ALT is written in full.
    pub fn length(&self) -> i64 {
        if matches!(self.kind, VariantKind::Bnd(_)) {
            0
        } else if self.kind == VariantKind::Inv || self.alternate.first() == Some(&b'<') {
            self.suggested
        } else {
            self.alternate.len() as i64 - self.reference.len() as i64
        }
    }
    /// Test literal identity within one chromosome. A matching length
    /// alone must not combine two haplotypes carrying different sequences.
    pub fn same(&self, b: &Self) -> bool {
        self.pos == b.pos && self.reference == b.reference && self.alternate == b.alternate
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn keep_placement_estimate_separate_from_a_literal_allele() {
        let mut v = Variant::new(199, vec![b'C'], vec![b'C'; 301], (100, 400));
        v.suggested = 325;
        v.imprecise = true;
        assert_eq!(v.length(), 300);
        assert_eq!(v.suggested, 325);
        v.alternate = b"<INS>".to_vec();
        assert_eq!(v.length(), 325);
        v.suggested = -1000;
        v.alternate = b"<DEL>".to_vec();
        assert_eq!(v.length(), -1000);
    }
    #[test]
    fn genotype_and_confidence_from_counts() {
        for (r, a, g) in [
            (1, 7, Genotype::Alt),
            (1, 6, Genotype::Het),
            (6, 1, Genotype::Het),
            (7, 1, Genotype::Ref),
            (0, 1, Genotype::Het),
        ] {
            assert_eq!(
                Support {
                    reference: r,
                    alternate: a,
                    unknown: 0
                }
                .long_genotype(),
                g
            );
        }
        let s = Support {
            alternate: 6,
            ..Support::default()
        };
        assert_eq!(s.quality(Genotype::Alt, false), (353, 68));
        assert_eq!(s.quality(Genotype::Alt, true), (20, 68));

        // Encoding a phased heterozygote as 4 or 5 used to select
        // the homozygous ALT likelihood, yielding GQ 20 instead of 170.
        let balanced = Support {
            alternate: 5,
            reference: 5,
            unknown: 0,
        };
        assert_eq!(balanced.quality(Genotype::Het, false).1, 170);
        assert_eq!(balanced.quality(Genotype::Alt, false).1, 20);
    }
}
