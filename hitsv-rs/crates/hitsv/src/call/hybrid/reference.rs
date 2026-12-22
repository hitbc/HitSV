//! A sparse long-read assembly can miss an entire haplotype. Before
//! accepting a homozygous alternate call, check for direct evidence that
//! the reference junction remains intact on the other chromosome.
use super::{Segment, Variant, VariantKind};
use rustc_hash::FxHashSet;

fn contains(haystack: &[u8], needle: &[u8]) -> bool {
    haystack.windows(needle.len()).any(|w| w == needle)
}

fn probes<'a>(bp: usize, reference: &'a [u8], projected: &[u8], assembly: &[u8]) -> Vec<&'a [u8]> {
    let mut probes = vec![];
    for flank in [15, 30, 45] {
        let Some(lo) = bp.checked_sub(flank) else {
            continue;
        };
        let Some(key) = reference.get(lo..bp + flank) else {
            continue;
        };
        if !key.iter().all(|&b| crate::dna::word_code(b) < 4)
            || contains(projected, key)
            || contains(assembly, key)
            || reference
                .windows(key.len())
                .filter(|w| *w == key)
                .take(2)
                .count()
                != 1
        {
            continue;
        }
        probes.push(key)
    }
    probes
}

fn spanning<S: AsRef<[u8]>>(keys: &[&[u8]], reads: impl Iterator<Item = (usize, bool, S)>) -> bool {
    let mut seen = FxHashSet::default();
    let mut strands = [false; 2];
    for (start, reverse, s) in reads {
        if keys.iter().any(|k| contains(s.as_ref(), k)) && seen.insert((start, reverse)) {
            strands[usize::from(reverse)] = true;
            if seen.len() >= 3 && strands[0] && strands[1] {
                return true;
            }
        }
    }
    false
}

pub(super) fn supported(v: &Variant, short: &Segment, genome: &[u8], len: usize) -> bool {
    let Some(assembly) = v.contig.as_deref() else {
        return false;
    };
    if !matches!(v.kind, VariantKind::Ins | VariantKind::Del) || v.imprecise {
        return false;
    }
    let first = v.pos + 1;
    let last = v.pos + v.reference.len();
    let lo = first.saturating_sub(len);
    let hi = (last + len).min(genome.len());
    let projected = [&genome[lo..first], &v.alternate[1..], &genome[last..hi]].concat();
    let reference = &genome[lo..hi];
    let check = |bp| {
        let keys = probes(bp - lo, reference, &projected, &assembly.bases);
        if keys.is_empty() {
            return false;
        }
        let reads = short
            .overlap(bp - 1..bp + 1)
            .filter(|r| r.flags & 0xf04 == 0 && r.mapq >= 20 && r.pos < bp && r.end > bp)
            .map(|r| (r.pos, r.reverse(), short.seq(r)));
        spanning(&keys, reads)
    };
    check(first) || (last != first && check(last))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna::Generator;

    #[test]
    fn reference_bridge_must_be_absent_from_both_alternate_sequences() {
        let mut rng = Generator(6146);
        let genome: Vec<_> = (0..200)
            .map(|_| b"ACGT"[(rng.advance() & 3) as usize])
            .collect();
        let allele = [&genome[..80], &genome[123..]].concat();
        assert_eq!(probes(80, &genome, &allele, &allele).len(), 3);
        assert!(probes(80, &genome, &genome, &allele).is_empty());
        assert!(probes(80, &genome, &allele, &genome).is_empty());
        assert!(probes(80, &[b'A'; 200], &allele, &allele).is_empty());
        assert!(probes(2, &genome, &allele, &allele).is_empty());
    }
    #[test]
    fn requires_distinct_starts_and_both_orientations() {
        let key = b"GCTAGCTTTATC".as_slice();
        let read = b"AGTCGCTAGCTTTATCCCAT".as_slice();
        let yes = [(1, false, read), (2, false, read), (3, true, read)];
        assert!(spanning(&[key], yes.into_iter()));
        assert!(!spanning(&[key], [yes[0], yes[0], yes[2]].into_iter()));
        assert!(!spanning(
            &[key],
            [yes[0], yes[1], (3, false, read)].into_iter()
        ));
        assert!(!spanning(
            &[key],
            [yes[0], yes[1], (3, true, &read[..11])].into_iter()
        ));
    }
}
