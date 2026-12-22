//! Conservative sequence evidence for an extra INFO value.
//! This module cannot change calls, genotypes, filters or coordinates.
#![forbid(unsafe_code)]

mod assembly;
pub use assembly::{Gap, assembled_copy, inverted_gaps};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Candidate {
    Dup,
    Inv,
}

impl Candidate {
    pub fn label(self) -> &'static str {
        match self {
            Self::Dup => "DUP",
            Self::Inv => "INV",
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Evidence {
    Candidate(Candidate),
    NoMatch,
    ReferenceMismatch,
    Unresolved,
}

fn concrete(seq: &[u8]) -> bool {
    seq.iter()
        .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
}

fn reverse_complement_match(reference: &[u8], alternate: &[u8]) -> bool {
    reference.len() == alternate.len()
        && !reference.eq_ignore_ascii_case(alternate)
        && reference.iter().rev().zip(alternate).all(|(a, b)| {
            matches!(
                (a.to_ascii_uppercase(), b.to_ascii_uppercase()),
                (b'A', b'T') | (b'T', b'A') | (b'G', b'C') | (b'C', b'G')
            )
        })
}

/// Recover the primitive period without trying every possible rotation.
fn period(seq: &[u8]) -> usize {
    let mut prefix = vec![0; seq.len()];
    for i in 1..seq.len() {
        let mut j = prefix[i - 1];
        while j > 0 && !seq[i].eq_ignore_ascii_case(&seq[j]) {
            j = prefix[j - 1];
        }
        prefix[i] = j + usize::from(seq[i].eq_ignore_ascii_case(&seq[j]));
    }
    let p = seq.len() - prefix[seq.len() - 1];
    if seq.len().is_multiple_of(p) {
        p
    } else {
        seq.len()
    }
}

/// VCF permits a breakpoint inside the copied interval. If the suffix
/// matches the left flank and the prefix matches the right, their total
/// span can prove an exact tandem copy without editing the record.
/// For multiple copies of a shorter unit, require an integral expansion
/// and at least one complete unit and 20 exact adjacent reference bases.
fn adjacent_copy(left: &[u8], right: &[u8], inserted: &[u8]) -> bool {
    let a = left
        .iter()
        .rev()
        .zip(inserted.iter().rev())
        .take_while(|(x, y)| x.eq_ignore_ascii_case(y))
        .count();
    if a == inserted.len() {
        return true;
    }
    let b = right
        .iter()
        .zip(inserted)
        .take_while(|(x, y)| x.eq_ignore_ascii_case(y))
        .count();
    if a + b >= inserted.len() {
        return true;
    }
    a + b >= 20 && period(inserted) <= a + b
}

/// Test a biallelic VCF allele against an oriented reference window. `start` is
/// the zero-based index of the first REF base in that window. Supply both
/// flanks when available. No allele or coordinate normalization is performed.
pub fn classify(
    window: &[u8],
    start: usize,
    reference: &[u8],
    alternate: &[u8],
    min_len: usize,
) -> Evidence {
    use Evidence::*;
    if reference.is_empty() || alternate.is_empty() || !concrete(reference) || !concrete(alternate)
    {
        return Unresolved;
    }
    let Some(rest) = window.get(start..) else {
        return Unresolved;
    };
    let Some(observed) = rest.get(..reference.len()) else {
        return Unresolved;
    };
    if !reference.eq_ignore_ascii_case(observed) {
        return ReferenceMismatch;
    }
    if alternate.len() > reference.len() {
        // Only accept simple left-anchored insertions. The anchor is part of
        // the left flank, never part of the inserted sequence.
        if reference.len() != 1 || !alternate[0].eq_ignore_ascii_case(&reference[0]) {
            return Unresolved;
        }
        let ins = &alternate[1..];
        if ins.len() < min_len {
            return NoMatch;
        }
        let boundary = start + 1;
        if adjacent_copy(&window[..boundary], &window[boundary..], ins) {
            return Candidate(crate::Candidate::Dup);
        }
        return NoMatch;
    }
    if reference.len() != alternate.len() || reference.len() < min_len {
        return NoMatch;
    }
    // Sequence-resolved replacements may include an unchanged left anchor.
    let anchored = reference.len() > min_len
        && reference[0].eq_ignore_ascii_case(&alternate[0])
        && reverse_complement_match(&reference[1..], &alternate[1..]);
    if anchored || reverse_complement_match(reference, alternate) {
        return Candidate(crate::Candidate::Inv);
    }
    NoMatch
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn new_copy_on_either_side_without_existing_repeat() {
        let seq = b"AGTCGGAA";
        for alt in [b"CAGTC", b"CGGAA"] {
            assert_eq!(
                classify(seq, 3, b"C", alt, 4),
                Evidence::Candidate(Candidate::Dup)
            );
        }
    }

    #[test]
    fn existing_tandem_and_boundary() {
        for (seq, pos) in [(&b"ACACAC"[..], 1), (b"AC", 1), (b"CAC", 0)] {
            assert_eq!(
                classify(seq, pos, b"C", b"CaC", 2),
                Evidence::Candidate(Candidate::Dup)
            );
        }
    }

    #[test]
    fn all_equivalent_breakpoints_preserve_the_same_copy() {
        let unit = b"AGTCTT";
        let seq = [&b"C"[..], unit, b"G"].concat();
        for split in 0..=unit.len() {
            let alt = [&seq[split..=split], &unit[split..], &unit[..split]].concat();
            assert_eq!(
                classify(&seq, split, &seq[split..=split], &alt, 6),
                Evidence::Candidate(Candidate::Dup)
            );
        }
    }

    #[test]
    fn integer_expansion_needs_a_complete_well_supported_unit() {
        let unit = b"AGTTG";
        let mut alt = vec![b'C'];
        alt.extend(unit.repeat(12));
        let positive = [&b"CC"[..], &unit.repeat(4), b"CAA"].concat();
        assert_eq!(
            classify(&positive, 1, b"C", &alt, 50),
            Evidence::Candidate(Candidate::Dup)
        );
        let short = [&b"CC"[..], &unit.repeat(3), b"CAA"].concat();
        assert_eq!(classify(&short, 1, b"C", &alt, 50), Evidence::NoMatch);
        alt[51] = b'C';
        assert_eq!(classify(&positive, 1, b"C", &alt, 50), Evidence::NoMatch);
        let unit = b"ACAGTGTACTCTCACTCGGTCCCCC";
        let almost = [&b"TC"[..], &unit[..23], b"T"].concat();
        let alt = [&b"C"[..], &unit.repeat(2)].concat();
        assert_eq!(classify(&almost, 1, b"C", &alt, 50), Evidence::NoMatch);
    }

    #[test]
    fn reverse_copy_is_not_an_in_place_inversion() {
        assert_eq!(
            classify(b"AGTCGGAA", 3, b"C", b"CGACT", 4),
            Evidence::NoMatch
        );
        for (r, a) in [(&b"AGTC"[..], &b"GACT"[..]), (b"CAGTC", b"CGACT")] {
            assert_eq!(classify(r, 0, r, a, 4), Evidence::Candidate(Candidate::Inv));
        }
        assert_eq!(classify(b"ACGT", 0, b"ACGT", b"ACGT", 4), Evidence::NoMatch);
    }

    #[test]
    fn conservative_guards() {
        assert_eq!(
            classify(b"GGTACC", 2, b"A", b"AGGT", 3),
            Evidence::ReferenceMismatch
        );
        for alt in [&b"T<INS>"[..], b"TGGN", b"TGG,TGA", b"AGGT"] {
            assert_eq!(classify(b"GGTACC", 2, b"T", alt, 3), Evidence::Unresolved);
        }
        assert_eq!(classify(b"GGTACC", 2, b"T", b"TGT", 3), Evidence::NoMatch);
        assert_eq!(classify(b"GGTACC", 2, b"T", b"TGGG", 3), Evidence::NoMatch);
        assert_eq!(classify(b"GGTACC", 2, b"TAC", b"T", 2), Evidence::NoMatch);
        assert_eq!(
            classify(b"GGTACC", usize::MAX, b"T", b"TACC", 2),
            Evidence::Unresolved
        );
    }
}
