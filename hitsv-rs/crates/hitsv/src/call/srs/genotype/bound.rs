//! Upper bounds for HitSV's fixed 2,6,24,2,32,1 read-genotyping preset.
//! A bound only rejects a projection after the quality-aware ungapped
//! shortcut has declined it. The exact score, when needed, comes from sw_lib.
use crate::dna::word_code;

/// Can the fixed Extd2 score at the full-query endpoint be at most
/// 'limit', including the floor of zero for absent or negative mqe?
pub(super) fn at_most(query: &[u8], target: &[u8], limit: i32) -> bool {
    debug_assert_eq!(query.len(), target.len());
    if limit < 0 || !(1..=192).contains(&query.len()) {
        return false;
    }
    let perfect = 2 * query.len() as i32;
    if limit >= perfect {
        return true;
    }
    // Three canonical mismatches lose 24 points. Every gap costs at
    // least 24. This handles strong reference votes in a short scan.
    if limit >= perfect - 24 && mismatches(query, target) {
        return true;
    }
    let need = (perfect - limit + 7) as usize / 8;
    missing_pieces(query, target, need) || lcs_ceiling(query, target) <= limit
}

/// Each disjoint query piece with no ungapped occurrence on any allowed
/// diagonal must contain a mismatch, an insertion, or an internal target
/// deletion. Charge eight points per such piece. A deletion can break at
/// most one piece. An insertion of g bases can touch at most g/3 + 2
/// pieces of length >=3, costing at least 2g + min(24+2g,32+g) relative
/// to a perfect query. This covers every charge, including both ends.
///
/// Only full-query mqe is eligible. Treat ambiguous bases as wildcards
/// and do not charge a trailing piece shorter than three. No estimate
/// from this routine is ever used as an alignment score.
fn missing_pieces(query: &[u8], target: &[u8], need: usize) -> bool {
    use crate::alignment::READ_RADIUS;
    const WIDTH: usize = 2 * READ_RADIUS + 1;
    const DIAGONALS: u64 = (1u64 << WIDTH) - 1;
    const _: () = assert!(WIDTH < 64);
    debug_assert!(query.len() == target.len() && query.len() <= 192);
    if need * 3 > query.len() {
        return false;
    }
    // Padding by the band radius makes bit d at offset i refer to
    // target[i + d - radius]. Four words cover 192 bases and both pads.
    let mut masks = [[0u64; 4]; 5];
    for (j, &base) in target.iter().enumerate() {
        let bit = j + READ_RADIUS;
        masks[word_code(base) as usize][bit / 64] |= 1u64 << (bit % 64);
    }
    let wildcard = masks[4];
    for mask in &mut masks[..4] {
        for (word, unknown) in mask.iter_mut().zip(wildcard) {
            *word |= unknown;
        }
    }
    // An ambiguous query can hit any target base, never a padding bit.
    masks[4] = std::array::from_fn(|i| masks[0][i] | masks[1][i] | masks[2][i] | masks[3][i]);
    let mut live = DIAGONALS;
    let mut start = 0;
    let mut missing = 0;
    for (i, &base) in query.iter().enumerate() {
        let mask = &masks[word_code(base) as usize];
        let j = i / 64;
        let pair = mask[j] as u128 | (mask[j + 1] as u128) << 64;
        live &= (pair >> (i % 64)) as u64;
        if live == 0 && i >= start + 2 {
            missing += 1;
            if missing == need {
                return true;
            }
            live = DIAGONALS;
            start = i + 1;
        }
    }
    false
}

fn mismatches(query: &[u8], target: &[u8]) -> bool {
    let mut count = 0;
    for (&a, &b) in query.iter().zip(target) {
        if a != b && word_code(a) < 4 && word_code(b) < 4 {
            count += 1;
            if count == 3 {
                return true;
            }
        }
    }
    false
}

/// Let d be the number of query bases outside a longest common
/// subsequence, treating ambiguous bases as wildcards. Every full-query
/// alignment spends at least d bases on canonical mismatches or query
/// insertions. A mismatch loses 8. For g>0 inserted bases, even a single
/// gap loses 2g + min(24 + 2g, 32 + g). Splitting a gap only costs more.
/// Thus the smallest possible loss is the minimum of all mismatches
/// and all insertions. Ignoring target deletions, the band and Z-drop
/// only loosens this bound. Never use it for a partial-query peak.
fn lcs_ceiling(query: &[u8], target: &[u8]) -> i32 {
    let common = match query.len() {
        1..=64 => lcs::<1>(query, target),
        65..=128 => lcs::<2>(query, target),
        129..=192 => lcs::<3>(query, target),
        _ => unreachable!(),
    };
    let n = query.len() as i32;
    let d = n - common as i32;
    let loss = (8 * d).min(24 + 4 * d).min(32 + 3 * d);
    (2 * n - loss).max(0)
}

/// The set bits of the row mark the first query prefix achieving each
/// LCS length. For each target base, subtract the previous row shifted
/// left by one (with an initial 1) from the union of hits and old bits.
/// Each borrow stops at the first eligible bit of its interval.
fn lcs<const N: usize>(query: &[u8], target: &[u8]) -> u32 {
    let mut mask = [[0u64; N]; 5];
    for (i, &base) in query.iter().enumerate() {
        mask[word_code(base) as usize][i / 64] |= 1u64 << (i % 64);
    }
    // Relax unknowns on either axis, including lower-case input. Leave
    // padding bits clear so an odd final word never creates extra hits.
    let unknown = mask[4];
    for letter in &mut mask[..4] {
        for (hits, wildcard) in letter.iter_mut().zip(unknown) {
            *hits |= wildcard;
        }
    }
    mask[4].fill(u64::MAX);
    mask[4][N - 1] >>= (64 * N) - query.len();

    let mut row = [0u64; N];
    for &base in target {
        let hits = &mask[word_code(base) as usize];
        let (mut shift, mut borrow) = (1u64, false);
        for (old, &bits) in row.iter_mut().zip(hits) {
            let x = *old | bits;
            let y = (*old << 1) | shift;
            shift = *old >> 63;
            let (diff, b1) = x.overflowing_sub(y);
            let (diff, b2) = diff.overflowing_sub(u64::from(borrow));
            borrow = b1 || b2;
            *old = x & !diff;
        }
    }
    row.into_iter().map(u64::count_ones).sum()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        alignment::{Aligner, DEFAULT_BUDGET},
        dna::Generator,
    };
    use anyhow::Result;

    fn scalar(query: &[u8], target: &[u8]) -> u32 {
        let mut row = vec![0; query.len() + 1];
        for &b in target {
            let mut diag = 0;
            for (i, &a) in query.iter().enumerate() {
                let prev = row[i + 1];
                let hit = a == b || word_code(a) == 4 || word_code(b) == 4;
                row[i + 1] = prev.max(row[i]).max(diag + u32::from(hit));
                diag = prev;
            }
        }
        row[query.len()]
    }

    /// Direct search, independent of packed masks, including the two
    /// extreme diagonals and unaligned partial words.
    fn count_missing(query: &[u8], target: &[u8]) -> usize {
        use crate::alignment::READ_RADIUS;
        let mut start = 0;
        let mut count = 0;
        for end in 1..=query.len() {
            let n = end - start;
            if n < 3 {
                continue;
            }
            let present = (start.saturating_sub(READ_RADIUS)
                ..=(start + READ_RADIUS).min(target.len() - n))
                .any(|j| {
                    query[start..end]
                        .iter()
                        .zip(&target[j..j + n])
                        .all(|(&a, &b)| {
                            let (a, b) = (word_code(a), word_code(b));
                            a == b || a == 4 || b == 4
                        })
                });
            if !present {
                count += 1;
                start = end;
            }
        }
        count
    }

    #[test]
    fn disjoint_words_preserve_every_possible_full_query_score() -> Result<()> {
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        let mut rng = Generator(187);
        let mut draw = |n| (rng.advance() >> 9) as usize % n;
        for n in [
            1, 2, 3, 30, 31, 33, 63, 64, 65, 92, 127, 128, 129, 150, 191, 192,
        ] {
            for trial in 0..77 {
                let mut q = (0..n).map(|_| b"ACGT"[draw(4)]).collect::<Vec<_>>();
                let mut t = q.clone();
                let offset = (trial % 33).min(n);
                if trial % 2 == 0 {
                    t.rotate_left(offset);
                } else {
                    t.rotate_right(offset);
                }
                for _ in 0..draw(n + 1) {
                    let alphabet: &[u8] = if trial % 4 == 0 { b"ACGTN=ra" } else { b"ACGT" };
                    let s = if draw(2) == 1 { &mut q } else { &mut t };
                    s[draw(n)] = alphabet[draw(alphabet.len())];
                }
                let count = count_missing(&q, &t);
                if count > 0 {
                    assert!(missing_pieces(&q, &t, count), "len={n} trial={trial}");
                }
                assert!(!missing_pieces(&q, &t, count + 1), "len={n} trial={trial}");
                let score = a.read_score(&q, &t)?;
                assert!(
                    score <= (2 * n as i32 - 8 * count as i32).max(0),
                    "len={n} trial={trial} score={score} missing={count}"
                );
                assert!(!at_most(&q, &t, score - 1));
            }
        }
        Ok(())
    }

    #[test]
    fn wildcard_rows_and_bound_agree_with_independent_scores() -> Result<()> {
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        let mut rng = Generator(72891);
        for n in [1, 3, 20, 49, 63, 64, 65, 127, 128, 129, 150, 151, 191, 192] {
            let mut draw = |max| (rng.advance() >> 8) as usize % max;
            for i in 0..36 {
                let q: Vec<_> = (0..n)
                    .map(|_| b"ACGTNRac"[draw(if i % 4 == 0 { 8 } else { 4 })])
                    .collect();
                let mut t = q.clone();
                let sh = draw(n);
                if i % 3 == 0 {
                    t.rotate_left(sh);
                }
                for _ in 0..draw(n + 1) {
                    t[draw(n)] = b"ACGTR=an"[draw(if i % 5 == 0 { 8 } else { 4 })];
                }
                let len = scalar(&q, &t);
                let packed = match n {
                    1..=64 => lcs::<1>(&q, &t),
                    65..=128 => lcs::<2>(&q, &t),
                    _ => lcs::<3>(&q, &t),
                };
                assert_eq!(packed, len, "len={n} trial={i}");
                let score = a.read_score(&q, &t)?;
                assert!(
                    score <= lcs_ceiling(&q, &t),
                    "len={n} trial={i} score={score}"
                );
                assert!(!at_most(&q, &t, score - 1));
            }
        }
        Ok(())
    }
}
