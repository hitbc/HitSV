//! Two-pass VNTR correction, following MainDBGHandler1::errorCorrection.
//! Short reads vote in a frozen table. Both short reads and long fragments
//! may be repaired, so evidence never depends on read order.
use rustc_hash::FxHashMap;

const K: usize = 65;
const TRUSTED: u32 = 5;
// A singleton only needs the first read ID. With at most 60,000 reads
// per region, this index fits beside the count.
#[derive(Clone, Copy)]
struct Depth {
    count: u32,
    first: u32,
}
type Depths<'a> = FxHashMap<&'a [u8], Depth>;

/// Choose the best supported extension of a 64-base context. Leave ties
/// unresolved. Never change the interior of the word or introduce an N.
fn extension(word: &[u8], at: usize, counts: &Depths<'_>) -> Option<u8> {
    let mut key = [0; K];
    key.copy_from_slice(word);
    let mut support = TRUSTED - 1;
    let mut chosen = None;
    for base in b"ACGT" {
        if *base == word[at] {
            continue;
        }
        key[at] = *base;
        if let Some(&Depth { count: n, .. }) = counts.get(key.as_slice()) {
            if n > support {
                support = n;
                chosen = Some(*base);
            } else if n == support {
                chosen = None;
            }
        }
    }
    chosen
}

/// A corrected base can make the next overlapping word reliable. Keep
/// provisional edits in a private buffer and reject the entire correction
/// if more than one called base or more than one N would change.
fn repair(seq: &mut [u8], counts: &Depths<'_>) -> Option<[Option<usize>; 2]> {
    let mut changed = [None; 2];
    let n = seq.len() + 1 - K;
    for reverse in [false, true] {
        let mut retry = false;
        let end = if reverse { 0 } else { K - 1 };
        for i in 0..n {
            let start = if reverse { n - i - 1 } else { i };
            let word = &seq[start..start + K];
            if counts.get(word).is_some_and(|d| d.count > 1) {
                continue;
            }
            let Some(base) = extension(word, end, counts) else {
                retry = true;
                continue;
            };
            let at = start + end;
            if changed[usize::from(seq[at] == b'N')].replace(at).is_some() {
                return None;
            }
            seq[at] = base;
        }
        if !retry {
            break;
        }
    }
    Some(changed)
}

/// Build immutable 65-mer counts from the first n_short sequences.
/// Try both directions and revert edits on reads exceeding the allowed
/// number of changed bases. Long fragments only receive corrections.
pub(super) fn correct(reads: &mut [Vec<u8>], n_short: usize) {
    let mut counts = Depths::default();
    // Every original 65-mer of a short read contributed a vote unless
    // it contained N. Without an N or a singleton, neither pass can make
    // the first edit. Long reads do not vote and must be checked in full.
    let mut repairable = vec![false; n_short];
    for (id, read) in reads[..n_short].iter().enumerate() {
        let mut valid = 0;
        for (i, &base) in read.iter().enumerate() {
            valid = if base == b'N' {
                repairable[id] = true;
                0
            } else {
                valid + 1
            };
            if valid >= K {
                counts
                    .entry(&read[i + 1 - K..=i])
                    .or_insert(Depth {
                        count: 0,
                        first: id as u32,
                    })
                    .count += 1;
            }
        }
    }
    let mut trusted = false;
    for depth in counts.values() {
        trusted |= depth.count >= TRUSTED;
        if depth.count == 1 {
            repairable[depth.first as usize] = true;
        }
    }
    if !trusted {
        return;
    }
    let mut edits = vec![];
    let mut scratch = Vec::new();
    for (id, read) in reads.iter().enumerate() {
        if read.len() < K || (id < n_short && !repairable[id]) {
            continue;
        }
        scratch.clear();
        scratch.extend_from_slice(read);
        if let Some(changed) = repair(&mut scratch, &counts) {
            for j in changed.into_iter().flatten() {
                edits.push((id, j, scratch[j]));
            }
        }
    }
    drop(counts);
    for (id, j, b) in edits {
        reads[id][j] = b;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna::Generator;

    fn template() -> Vec<u8> {
        let mut rng = Generator(2115);
        (0..150)
            .map(|_| b"ACGT"[(rng.advance() >> 19) as usize % 4])
            .collect()
    }

    fn change(seq: &mut [u8], i: usize) {
        seq[i] = if seq[i] == b'G' { b'A' } else { b'G' };
    }

    #[test]
    fn skipping_proven_clean_reads_matches_two_complete_passes() {
        let mut rng = Generator(9867);
        for round in 0..48 {
            let mut reads = vec![template(); 18];
            for read in &mut reads[6..] {
                for _ in 0..round % 6 {
                    let j = (rng.advance() >> 17) as usize % read.len();
                    read[j] = b"ACGTNR"[(rng.advance() >> 18) as usize % 6];
                }
            }
            let n_short = 12;
            let mut counts = Depths::default();
            for read in &reads[..n_short] {
                for word in read.windows(K).filter(|w| !w.contains(&b'N')) {
                    counts
                        .entry(word)
                        .or_insert(Depth { count: 0, first: 0 })
                        .count += 1;
                }
            }
            let mut expected = reads.clone();
            for read in &mut expected {
                let mut trial = read.clone();
                if repair(&mut trial, &counts).is_some() {
                    *read = trial;
                }
            }
            correct(&mut reads, n_short);
            assert_eq!(reads, expected);
        }
    }

    #[test]
    fn singleton_at_either_end_or_interior_uses_the_matching_direction() {
        let original = template();
        for i in 0..original.len() {
            let mut reads = vec![original.clone(); 6];
            // Include C -> G. In both directions the upstream skip table
            // used ACCT instead of ACGT and discarded G when repairing C.
            for &base in b"ACGTN" {
                reads[5][i] = base;
                correct(&mut reads, 6);
                assert_eq!(reads[5], original, "base {base} at {i}");
            }
        }
    }

    #[test]
    fn corrections_are_limited_per_class_and_are_rolled_back_together() {
        let original = template();
        let mut reads = vec![original.clone(); 6];
        change(&mut reads[5], 0);
        change(&mut reads[5], 149);
        let bad = reads[5].clone();
        correct(&mut reads, 6);
        assert_eq!(reads[5], bad);
        reads[5][0] = b'N';
        correct(&mut reads, 6);
        assert_eq!(reads[5], original);
        reads[5][0] = b'N';
        reads[5][149] = b'N';
        let bad = reads[5].clone();
        correct(&mut reads, 6);
        assert_eq!(reads[5], bad);
    }

    #[test]
    fn long_fragments_cannot_cast_short_read_votes() {
        let original = template();
        let mut reads = vec![original.clone(); 10];
        change(&mut reads[9], 149);
        let altered = reads[9].clone();
        correct(&mut reads, 4);
        assert_eq!(reads[9], altered);
        correct(&mut reads, 5);
        assert_eq!(reads[9], original);
    }

    #[test]
    fn counts_remain_frozen_and_ties_preserve_the_input() {
        let original = template();
        let mut variant = original.clone();
        change(&mut variant, 149);
        let mut reads = vec![original.clone(); 5];
        reads.extend(vec![variant; 5]);
        let mut gap = original.clone();
        gap[149] = b'N';
        reads.extend([gap.clone(), vec![], vec![b'N'; 64]]);
        correct(&mut reads, 10);
        assert_eq!(reads[10], gap);
        reads.swap(5, 10);
        correct(&mut reads, 10);
        assert_eq!(reads[5], original);
        assert_eq!(reads[11], Vec::<u8>::new());
        assert_eq!(reads[12], vec![b'N'; 64]);
    }
}
