//! Rescue incomplete insertions using aligned remote mates or compatible
//! homopolymer ends. Original local read placements remain the two anchors.
mod alu;
mod donor;
pub(super) use alu::alu;
pub(super) use donor::remote;

use super::{
    greedy::{Assembly, Placement},
    reads::Segment,
};
use crate::call::variant::Variant;

/// Join the retained ends, rebase right-hand placements and count a
/// shared physical read only once. The left placement wins duplicates.
fn join(left: &Assembly, right: &Assembly, trim: usize, middle: &[u8], head: usize) -> Assembly {
    let mut bases = left.bases[..left.bases.len() - trim].to_vec();
    bases.extend_from_slice(middle);
    let offset = bases.len() as i64 - head as i64;
    bases.extend_from_slice(&right.bases[head..]);
    let mut placements = left.placements.clone();
    for p in &right.placements {
        if !placements.iter().any(|old| old.read == p.read) {
            placements.push(Placement {
                read: p.read,
                offset: p.offset + offset,
            });
        }
    }
    Assembly {
        bases,
        placements,
        k: left.k.min(right.k),
    }
}

fn tail(seq: &[u8], head: bool) -> Option<(u8, usize, usize)> {
    let range = if head {
        0..seq.len().min(18)
    } else {
        seq.len().saturating_sub(18)..seq.len()
    };
    for i in range {
        let base = seq[i];
        if !matches!(base, b'A' | b'T') {
            continue;
        }
        let mut lo = i;
        let mut hi = i + 1;
        while lo > 0 && seq[lo - 1] == base {
            lo -= 1;
        }
        while hi < seq.len() && seq[hi] == base {
            hi += 1;
        }
        if hi - lo >= 12 && (if head { seq.len() - hi } else { lo }) >= 60 {
            return Some((base, lo, hi));
        }
    }
    None
}

pub(super) fn poly_tail(assemblies: &[Assembly], reference: &[u8]) -> Option<Assembly> {
    for a in assemblies {
        let Some((b, s, t)) = tail(&a.bases, false) else {
            continue;
        };
        if reference
            .windows(14)
            .enumerate()
            .filter(|(i, w)| w.iter().all(|&x| x == b) && (*i == 0 || reference[*i - 1] != b))
            .take(2)
            .count()
            >= 2
        {
            continue;
        }
        for r in assemblies {
            if std::ptr::eq(a, r) {
                continue;
            }
            if let Some((c, x, y)) = tail(&r.bases, true)
                && b == c
            {
                let run = vec![b; (t - s).max(y - x)];
                return Some(join(a, r, a.bases.len() - s, &run, y));
            }
        }
    }
    None
}

// Prefer the observed allele when two independent reads span the whole
// join. Two partially overlapping poly-A/T tails alone do not establish
// the number of copies of the repeated base.
const EDGE: usize = 12;

fn spans_join<S: AsRef<[u8]>>(key: &[u8], reads: impl Iterator<Item = (usize, bool, S)>) -> bool {
    let mut first = None;
    for (pos, reverse, seq) in reads {
        if seq.as_ref().windows(key.len()).any(|w| w == key) {
            let start = (pos, reverse);
            if first.is_some_and(|s| s != start) {
                return true;
            }
            first = Some(start);
        }
    }
    false
}

fn lacks_anchor(bases: &[u8]) -> bool {
    b"AT"
        .iter()
        .any(|&base| bases.iter().filter(|&&b| b != base).take(EDGE).count() < EDGE)
}

pub(super) fn validate_join(v: &mut Variant, seg: &Segment, genome: &[u8], len: usize) -> bool {
    let bp = v.pos + 1;
    let ins = &v.alternate[1..];
    if v.reference.len() != 1 || ins.len() + 2 * EDGE > len || bp < EDGE || bp + EDGE > genome.len()
    {
        return true;
    }
    let key = [&genome[bp - EDGE..bp], ins, &genome[bp..bp + EDGE]].concat();
    let local = &genome[bp.saturating_sub(len)..(bp + len).min(genome.len())];
    let unique = !key.contains(&b'N') && !local.windows(key.len()).any(|w| w == key);
    let reads = seg
        .overlap(bp.saturating_sub(len)..bp + len)
        .filter(|r| r.flags & 0xf04 == 0 && r.mapq >= 10)
        .map(|r| (r.start(), r.reverse(), seg.seq(r)));
    if unique && spans_join(&key, reads) {
        v.imprecise = false;
        return true;
    }
    // Keep longer joins and those with enough non-tail sequence to
    // anchor the inferred insertion, even if no single read crosses it.
    !lacks_anchor(ins)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn short_polymer_length_needs_independent_bridges() {
        let key = [
            b"GTAGTTCCGAGC".to_vec(),
            vec![b'A'; 60],
            b"TGTCTTCAACGC".to_vec(),
        ]
        .concat();
        let read = (22, false, key.as_slice());
        assert!(!spans_join(
            &key,
            [read, read, (5, true, &key[1..])].into_iter()
        ));
        assert!(spans_join(
            &key,
            [read, (23, false, key.as_slice())].into_iter()
        ));
        assert!(lacks_anchor(&key[11..74]));
        assert!(!lacks_anchor(&key));
        assert!(lacks_anchor(&[b'T'; 70]));
    }

    #[test]
    fn join_compatible_tails() {
        let build = |bases| Assembly {
            bases,
            placements: vec![],
            k: 26,
        };
        let a = build([vec![b'G'; 88], vec![b'A'; 15]].concat());
        let b = build([vec![b'A'; 25], vec![b'C'; 75]].concat());
        let c = poly_tail(&[a, b], b"GCTCTCAT").unwrap();
        assert_eq!(
            c.bases,
            [vec![b'G'; 88], vec![b'A'; 25], vec![b'C'; 75]].concat()
        );
    }
}
