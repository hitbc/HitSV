//! Short-read signal filters. Apply these before quality categorization.
//! The original base qualities are required for comparisons of means.
use super::ReadInfo;

/// At least eight runs ensure some sequence complexity.
pub(super) fn compact(seq: &[u8]) -> bool {
    seq.windows(2).filter(|v| v[0] != v[1]).take(7).count() == 7
}

/// Check clipped reads against the adjacent aligned bases and their
/// original (unbinned) quality. Ignore a near-pure A/T terminal tract.
pub(super) fn passes(r: &ReadInfo, seq: &[u8], qual: &[u8]) -> bool {
    if r.middle() < 20 || !compact(seq) {
        return false;
    }
    let (a, b) = (r.left(), r.len() - r.right());
    let excess = |s: &[u8]| {
        b"AT"
            .iter()
            .copied()
            .any(|c| s.iter().filter(|&&x| x == c).count() > 18)
    };
    if a > 0 && excess(&seq[a..a + 20]) || r.right() > 0 && excess(&seq[b - 20..b]) {
        return false;
    }
    if a == 0 && r.right() == 0 {
        return true;
    }
    let mean = |v: &[u8]| v.iter().map(|&x| x as u64).sum::<u64>() as f64 / v.len() as f64;
    let cutoff = 0.6 * mean(&qual[a..b]);
    (a != 0 && mean(&qual[..=a]) >= cutoff) || (r.right() != 0 && mean(&qual[b - 1..]) >= cutoff)
}

/// Count independent clusters of high-quality mismatches and gaps,
/// treating adjacent query offsets as a single error. The third cluster
/// is sufficient evidence for the compact mismatch signal.
pub(super) fn independent(
    r: &ReadInfo,
    cigar: &[u32],
    seq: &[u8],
    qual: &[u8],
    genome: &[u8],
) -> bool {
    let (mut q, mut t) = (0, r.pos);
    let mut last = None;
    let mut count = 0;
    let mut add = |i: usize| {
        if last.is_none_or(|p: usize| i > p + 1) {
            count += 1;
        }
        last = Some(i);
        count >= 3
    };
    for &op in cigar {
        let n = (op >> 4) as usize;
        match op & 15 {
            0 | 7 | 8 => {
                if q + n > seq.len() || t + n > genome.len() {
                    return false;
                }
                let (reads, tail) = seq[q..q + n].as_chunks::<8>();
                let (targets, rest) = genome[t..t + n].as_chunks::<8>();
                for (i, (&a, &b)) in reads.iter().zip(targets).enumerate() {
                    for j in crate::dna::different_bytes(a, b) {
                        let k = q + i * 8 + j;
                        if qual[k] >= 20 && add(k) {
                            return true;
                        }
                    }
                }
                for (i, (a, b)) in tail.iter().zip(rest).enumerate() {
                    let k = q + reads.len() * 8 + i;
                    if a != b && qual[k] >= 20 && add(k) {
                        return true;
                    }
                }
                q += n;
                t += n;
            }
            1 => {
                for i in 0..n {
                    if add(q + i) {
                        return true;
                    }
                }
                q += n;
            }
            2 => {
                if add(q) {
                    return true;
                }
                t += n;
            }
            3 => t += n,
            4 | 5 => return false,
            _ => {}
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clip_quality_uses_original_phred_and_checks_the_aligned_side() {
        let mut r = ReadInfo {
            layout: super::super::layout::Geometry {
                len: 40,
                left: 8,
                ..Default::default()
            }
            .into(),
            ..ReadInfo::default()
        };
        let mut seq = b"ACGT".repeat(10);
        let mut qual = [40; 40];
        qual[..8].fill(22); // Including the first aligned base gives exactly 24.
        assert!(passes(&r, &seq, &qual));
        qual[0] = 21;
        assert!(!passes(&r, &seq, &qual));
        qual.fill(40);
        seq[8..27].fill(b'A');
        assert!(!passes(&r, &seq, &qual));
        r.layout = super::super::layout::Geometry {
            left: 21,
            ..r.layout.get()
        }
        .into();
        assert!(!passes(&r, &seq, &qual));
    }

    #[test]
    fn adjacent_differences_and_low_quality_bases_do_not_create_extra_signals() {
        let r = ReadInfo {
            pos: 3,
            layout: super::super::layout::Geometry {
                len: 29,
                ..Default::default()
            }
            .into(),
            ..ReadInfo::default()
        };
        let genome = [b'A'; 32];
        let mut seq = [b'A'; 29];
        let mut qual = [20; 29];
        let cigar = [29 << 4];
        let check = |q: &[u8], t: &[u8]| independent(&r, &cigar, q, t, &genome);
        for i in [0, 7, 8, 9] {
            seq[i] = b'C';
        }
        assert!(!check(&seq, &qual));
        seq[28] = b'G';
        qual[28] = 19;
        assert!(!check(&seq, &qual));
        qual[28] = 20;
        assert!(check(&seq, &qual));
        // A 3 bp insertion contributes one group, a deletion another.
        let mixed = [4 << 4, (3 << 4) | 1, 9 << 4, (2 << 4) | 2, 13 << 4];
        seq.fill(b'A');
        assert!(!independent(&r, &mixed, &seq, &qual, &genome));
        seq[27] = b'G';
        assert!(independent(&r, &mixed, &seq, &qual, &genome));
    }
}
