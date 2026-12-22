//! Streaming diploid score comparison for a cluster of supplied sites.
//! Keep one tally per unordered pair, independent of read depth. Allele 0
//! is the reference and alleles 1..=n follow input order.
use super::Evidence;
use std::cmp::Reverse;

#[derive(Clone, Copy, Default)]
pub(super) struct Score {
    pub value: i32,
    pub indel: bool,
}

#[derive(Default)]
struct Pair {
    i: usize,
    j: usize,
    score: i64,
    gaps: usize,
    left: Evidence,
    right: Evidence,
}

fn vote(e: &mut Evidence, allele: i32, competing: i32) {
    // A strict ten-point lead is required in either direction.
    if allele > competing + 10 {
        e.alternate += 1;
    } else if competing > allele + 10 {
        e.reference += 1;
    } else {
        e.other += 1;
    }
}

pub(super) struct Competition {
    pairs: Vec<Pair>,
    n: usize,
    pub reads: usize,
}

impl Competition {
    pub fn new(n: usize) -> Self {
        let pairs = (0..=n)
            .flat_map(|i| {
                (i..=n).map(move |j| Pair {
                    i,
                    j,
                    ..Pair::default()
                })
            })
            .collect();
        Self { pairs, n, reads: 0 }
    }

    /// A projection outside the read's overlap contributes the reference
    /// score to pair selection but does not vote for the unobserved allele.
    pub fn observe(&mut self, row: &[Score], active: &[bool]) {
        debug_assert_eq!(row.len(), self.n + 1);
        debug_assert_eq!(row.len(), active.len());
        self.reads += 1;
        let reference = row[0].value;
        for pair in &mut self.pairs {
            let (i, j) = (pair.i, pair.j);
            let (a, b) = (row[i], row[j]);
            pair.score += i64::from(a.value.max(b.value));
            pair.gaps += usize::from(a.indel && b.indel);
            if i > 0 && active[i] {
                // Homozygotes still compete against REF and a floor of zero.
                vote(
                    &mut pair.left,
                    a.value,
                    reference.max(if i == j { 0 } else { b.value }),
                );
            }
            if i != j && active[j] {
                vote(&mut pair.right, b.value, reference.max(a.value));
            }
        }
    }

    /// Maximize the sum of each read's better score. Break ties by fewer
    /// unexplained gaps, then by the original nested loop order. An allele
    /// outside the winning pair is evaluated against the reference alone.
    pub fn select(&self) -> ((usize, usize), Vec<Evidence>) {
        let best = self
            .pairs
            .iter()
            .min_by_key(|p| (Reverse(p.score), p.gaps))
            .expect("the reference pair always exists");
        let votes = (1..=self.n)
            .map(|i| {
                if i == best.i {
                    best.left
                } else if i == best.j {
                    best.right
                } else {
                    // The first n+1 entries enumerate (REF, allele).
                    self.pairs[i].right
                }
            })
            .collect();
        ((best.i, best.j), votes)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna::Generator;

    #[test]
    fn two_alt_alleles_compete() {
        let mut m = Competition::new(2);
        for i in 0..10 {
            let mut row = [Score::default(); 3];
            row[1 + i % 2].value = 100;
            m.observe(&row, &[true; 3]);
        }
        let (pair, evidence) = m.select();
        assert_eq!(pair, (1, 2));
        assert_eq!(evidence[0].genotype(), "0/1");
        assert_eq!(evidence[1].genotype(), "0/1");
    }

    /// Independent dense, two-pass reference. Includes negative scores,
    /// unavailable haplotypes, ties, no observations and the largest cluster.
    #[test]
    fn tallies_match_retained_read_matrix() {
        let mut rng = Generator(118392);
        for n in 1..=super::super::MAX_ALTERNATES {
            for depth in [0, 1, 2, 7, 33, 120] {
                let mut matrix = Vec::new();
                let mut active = Vec::new();
                let mut m = Competition::new(n);
                for _ in 0..depth {
                    let has: Vec<_> = (0..=n)
                        .map(|i| i == 0 || !(rng.advance() >> 17).is_multiple_of(4))
                        .collect();
                    let mut row: Vec<Score> = Vec::new();
                    for &used in &has {
                        let score = if used {
                            Score {
                                value: ((rng.advance() >> 15) % 23) as i32 * 5 - 50,
                                indel: (rng.advance() >> 13) & 1 == 1,
                            }
                        } else {
                            row[0]
                        };
                        row.push(score);
                    }
                    m.observe(&row, &has);
                    matrix.push(row);
                    active.push(has);
                }
                let mut best = (i64::MIN, usize::MAX, 0, 0);
                for i in 0..=n {
                    for j in i..=n {
                        let score = matrix
                            .iter()
                            .map(|r| i64::from(r[i].value.max(r[j].value)))
                            .sum();
                        let gaps = matrix.iter().filter(|r| r[i].indel && r[j].indel).count();
                        if score > best.0 || (score == best.0 && gaps < best.1) {
                            best = (score, gaps, i, j);
                        }
                    }
                }
                let (pair, votes) = m.select();
                assert_eq!(pair, (best.2, best.3));
                assert_eq!(m.reads, depth);
                for i in 1..=n {
                    let other = if best.2 == i {
                        best.3
                    } else if best.3 == i {
                        best.2
                    } else {
                        0
                    };
                    let mut e = Evidence::default();
                    for (r, used) in matrix.iter().zip(&active) {
                        if !used[i] {
                            continue;
                        }
                        let diff = r[i].value
                            - r[0].value.max(if other == i { 0 } else { r[other].value });
                        match diff {
                            11.. => e.alternate += 1,
                            ..=-11 => e.reference += 1,
                            _ => e.other += 1,
                        }
                    }
                    assert_eq!(e, votes[i - 1]);
                }
            }
        }
    }
}
