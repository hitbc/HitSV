//! Evidence from gaps in one aligned haplotype. A phased genotype is
//! intentionally absent from the interface.
use super::{concrete, reverse_complement_match};

/// Offsets immediately before a gap on the reference and assembled contig.
/// Each gap is paired with the index of its unmodified call.
#[derive(Clone, Copy, Debug)]
pub struct Gap {
    pub record: usize,
    pub target: usize,
    pub query: usize,
    pub removed: usize,
    pub inserted: usize,
}

const EDGE: usize = 12;
/// Require two identical adjacent copies on a single haplotype. The allele
/// must be a literal insertion, and the neighboring copy must be collinear
/// with the reference over its full length. Permit a few substitutions in
/// the reference copy only. Both external flanks must be exact.
///
/// Paired lengths are contiguous aligned query/reference bases on either
/// side of the insertion, stopping at the first other gap.
pub fn assembled_copy(
    reference: &[u8],
    contig: &[u8],
    gap: Gap,
    paired: [usize; 2],
    min_len: usize,
) -> bool {
    let Gap {
        target: t,
        query: q,
        inserted: n,
        removed,
        ..
    } = gap;
    if removed != 0 || n < min_len.max(1) {
        return false;
    }
    let Some(end) = q.checked_add(n) else {
        return false;
    };
    let Some(ins) = contig.get(q..end) else {
        return false;
    };
    if !concrete(ins) {
        return false;
    }
    let Some(span) = n.checked_add(EDGE) else {
        return false;
    };
    for (before, after) in [(span, EDGE), (EDGE, span)] {
        if paired[0] < before || paired[1] < after || q < before || t < before {
            continue;
        }
        let (Some(te), Some(qe)) = (t.checked_add(after), end.checked_add(after)) else {
            continue;
        };
        if te > reference.len() || qe > contig.len() {
            continue;
        }
        let genome = &reference[t - before..te];
        let sample = &contig[q - before..qe];
        if !concrete(genome)
            || !sample[EDGE..EDGE + n].eq_ignore_ascii_case(ins)
            || !sample[EDGE + n..EDGE + 2 * n].eq_ignore_ascii_case(ins)
            || !genome[..EDGE].eq_ignore_ascii_case(&sample[..EDGE])
            || !genome[n + EDGE..].eq_ignore_ascii_case(&sample[2 * n + EDGE..])
        {
            continue;
        }
        let differences = genome[EDGE..EDGE + n]
            .iter()
            .zip(ins)
            .filter(|(a, b)| !a.eq_ignore_ascii_case(b))
            .take(6)
            .count();
        if differences <= (n / 20).min(5) {
            return true;
        }
    }
    false
}

fn supported(reference: &[u8], contig: &[u8], t: usize, q: usize, n: usize) -> bool {
    let (Some(t_end), Some(q_end)) = (t.checked_add(n), q.checked_add(n)) else {
        return false;
    };
    if t < EDGE
        || q < EDGE
        || t_end.saturating_add(EDGE) > reference.len()
        || q_end.saturating_add(EDGE) > contig.len()
    {
        return false;
    }
    let left = &reference[t - EDGE..t];
    let right = &reference[t_end..t_end + EDGE];
    concrete(left)
        && concrete(right)
        && left.eq_ignore_ascii_case(&contig[q - EDGE..q])
        && right.eq_ignore_ascii_case(&contig[q_end..q_end + EDGE])
        && reverse_complement_match(&reference[t..t_end], &contig[q..q_end])
}

// Alignment can trim equal edges, include one on just one side, or
// emit nearby substitutions separately. Replay both ends independently.
// The original gaps never move. Test the actual inverted length against
// the threshold and require the entire sequence and both outside flanks.
fn equivalent_inversion(
    reference: &[u8],
    contig: &[u8],
    first: Gap,
    span: usize,
    min_len: usize,
) -> bool {
    const SHIFT: isize = 8;
    if span.saturating_add(2 * SHIFT as usize) < min_len {
        return false;
    }
    if span >= min_len && supported(reference, contig, first.target, first.query, span) {
        return true;
    }
    for front in -SHIFT..=SHIFT {
        let (Some(t), Some(q)) = (
            first.target.checked_add_signed(front),
            first.query.checked_add_signed(front),
        ) else {
            continue;
        };
        for back in -SHIFT..=SHIFT {
            if front == 0 && back == 0 {
                continue;
            }
            if let Some(n) = span.checked_add_signed(back - front)
                && n >= min_len.max(1)
                && supported(reference, contig, t, q, n)
            {
                return true;
            }
        }
    }
    false
}

/// Find replacements represented by adjacent INS and DEL operations on
/// the same contig. The full replacement and both outside junctions must
/// be present. The returned record indices are the only annotation targets.
pub fn inverted_gaps(reference: &[u8], contig: &[u8], gaps: &[Gap], min_len: usize) -> Vec<usize> {
    let mut result = vec![];
    for i in 0..gaps.len() {
        let first = gaps[i];
        let (mut t, mut q) = (first.target, first.query);
        for (j, g) in gaps.iter().enumerate().skip(i).take(32) {
            if g.target < t
                || g.query < q
                || g.target - t != g.query - q
                || (g.removed == 0) == (g.inserted == 0)
            {
                break;
            }
            let (Some(nt), Some(nq)) = (
                g.target.checked_add(g.removed),
                g.query.checked_add(g.inserted),
            ) else {
                break;
            };
            t = nt;
            q = nq;
            if t > reference.len() || q > contig.len() {
                break;
            }
            let span = t - first.target;
            if j > i
                && q - first.query == span
                && equivalent_inversion(reference, contig, first, span, min_len)
            {
                result.extend(gaps[i..=j].iter().map(|g| g.record));
                break;
            }
        }
    }
    result.sort_unstable();
    result.dedup();
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn donor_can_differ_from_the_reference_but_must_be_identical_in_the_sample() {
        let flank = b"CGCTATTACCTACCA";
        let allele = b"AGACTGGACGCTGTCGTACGATCTCTGGCGTTCGTCCAAATCCTTAGCAGCACTGACTGG";
        let n = allele.len();
        let f = flank.len();
        let sample = [flank.as_slice(), allele, allele, flank].concat();
        let mut genome = [flank.as_slice(), allele, flank].concat();
        genome[f + 15] = b'A';
        assert_ne!(genome[f + 15], allele[15]);
        for bp in [f, f + n] {
            let gap = Gap {
                target: bp,
                query: bp,
                removed: 0,
                inserted: n,
                record: 5,
            };
            let lengths = [bp, genome.len() - bp];
            assert!(assembled_copy(&genome, &sample, gap, lengths, 50));
            let mut wrong = sample.clone();
            wrong[f + 15] = genome[f + 15];
            assert!(!assembled_copy(&genome, &wrong, gap, lengths, 50));
            wrong = sample.clone();
            wrong[f - 4] = b'N';
            assert!(!assembled_copy(&genome, &wrong, gap, lengths, 50));
            assert!(!assembled_copy(&genome, &sample, gap, [f; 2], 50));
            let mut divergent = genome.clone();
            divergent[f..f + 15].fill(b'C');
            assert!(!assembled_copy(&divergent, &sample, gap, lengths, 50));
            assert!(!assembled_copy(
                &genome,
                &sample,
                Gap {
                    target: usize::MAX,
                    ..gap
                },
                lengths,
                50
            ));
        }
    }

    fn fixtures() -> (Vec<u8>, Vec<u8>, [Gap; 2]) {
        let flank = b"CAGTCGTAGCGATTTACACACACG";
        let seq = b"AACGCCTGA".repeat(9);
        let alt = b"TCAGGCGTT".repeat(9);
        let reference = [flank.as_slice(), &seq, flank].concat();
        let contig = [flank.as_slice(), &alt, flank].concat();
        let x = flank.len();
        let gaps = [
            Gap {
                record: 7,
                target: x,
                query: x,
                inserted: seq.len(),
                removed: 0,
            },
            Gap {
                record: 11,
                target: x,
                query: x + seq.len(),
                inserted: 0,
                removed: seq.len(),
            },
        ];
        (reference, contig, gaps)
    }
    #[test]
    fn inversion_threshold_applies_after_restoring_equivalent_edges() {
        let mut reference = vec![b'C'; 90];
        reference[20..69].fill(b'A');
        reference[69] = b'T';
        let mut alt = reference.clone();
        alt[21..69].fill(b'T');
        // A + 48 A + T inverts to A + 48 T + T. A gap pair may omit
        // the unchanged outer bases or include a matching base on one side.
        for begin in 11..=22 {
            for end in 68..=79 {
                let gaps = [
                    Gap {
                        record: 1,
                        target: begin,
                        query: begin,
                        removed: 0,
                        inserted: end - begin,
                    },
                    Gap {
                        record: 2,
                        target: begin,
                        query: end,
                        removed: end - begin,
                        inserted: 0,
                    },
                ];
                let expected = begin >= 12 && end <= 78;
                assert_eq!(
                    !inverted_gaps(&reference, &alt, &gaps, 50).is_empty(),
                    expected,
                    "{begin}-{end}"
                );
                assert!(inverted_gaps(&reference, &alt, &gaps, 51).is_empty());
            }
        }
    }

    #[test]
    fn both_breakpoints_and_full_reverse_complement() {
        let (reference, mut contig, mut gaps) = fixtures();
        assert_eq!(inverted_gaps(&reference, &contig, &gaps, 50), [7, 11]);
        assert!(inverted_gaps(&reference, &contig, &gaps[..1], 50).is_empty());
        assert!(inverted_gaps(&reference, &contig, &gaps[1..], 50).is_empty());
        gaps[0].removed = 81;
        gaps[0].inserted = 0;
        gaps[1].inserted = 81;
        gaps[1].removed = 0;
        gaps[1].target += 81;
        gaps[1].query -= 81;
        assert_eq!(inverted_gaps(&reference, &contig, &gaps, 50), [7, 11]);
        contig[60] = b'N';
        assert!(inverted_gaps(&reference, &contig, &gaps, 50).is_empty());
    }
    #[test]
    fn independent_or_corrupt_evidence() {
        let (reference, mut contig, mut gaps) = fixtures();
        contig[gaps[0].query - 1] = b'N';
        assert!(inverted_gaps(&reference, &contig, &gaps, 50).is_empty());
        gaps[1].target = usize::MAX;
        assert!(inverted_gaps(&reference, &contig, &gaps, 50).is_empty());
    }
}
