//! Estimate oriented donor coordinates from remote mate placements,
//! then try the two anchored ends together before local realignment.
use super::join;
use crate::{
    alignment::{Aligner, Op, Path, Preset},
    call::{
        input::Targets,
        srs::{greedy::Assembly, reads::Fragment},
    },
    dna::revcomp_in_place,
};
use anyhow::Result;
use std::collections::BTreeMap;

#[derive(Debug, Clone, Copy)]
struct Projection {
    tid: u32,
    reverse: bool,
    /// Contig base zero in oriented reference coordinates. For reverse
    /// reads, use the negative of the exclusive end before reorientation.
    origin: i64,
    left: bool,
    support: usize,
}

/// Require at least two local and two remote reads. Offsets must differ
/// by more than 30 bases to orient the donor side. Stable ordering keeps
/// the coordinate order of equally supported projections.
fn projections(c: &Assembly, reads: &[Fragment]) -> Vec<Projection> {
    let mut targets = BTreeMap::<_, usize>::new();
    let mut local = vec![];
    let mut remote = vec![];
    for p in &c.placements {
        let r = &reads[p.read];
        if let Some(m) = r.remote {
            let source = if m.reversed {
                -((m.start + r.seq.len()) as i64)
            } else {
                m.start as i64
            };
            *targets
                .entry((m.tid, m.reversed, source - p.offset))
                .or_default() += 1;
            remote.push(p.offset);
        } else if r.start.is_some() {
            local.push(p.offset);
        }
    }
    if local.len() < 2 || remote.len() < 2 {
        return vec![];
    }
    local.sort_unstable();
    remote.sort_unstable();
    let (a, b) = (local[local.len() / 2], remote[remote.len() / 2]);
    if a.abs_diff(b) <= 30 {
        return vec![];
    }
    let mut result = targets
        .into_iter()
        .map(|((tid, reverse, origin), support)| Projection {
            tid,
            reverse,
            origin,
            left: a < b,
            support,
        })
        .collect::<Vec<_>>();
    result.sort_by_key(|p| std::cmp::Reverse(p.support));
    tracing::trace!(local = a, remote = b, ?result, "remote projections");
    result
}

/// Overlapping ends tolerate at most one mismatch per 20 aligned
/// bases. Disjoint ends need intervening reference bases from the donor.
fn bridge(
    a: &Assembly,
    b: &Assembly,
    p: Projection,
    q: Projection,
    targets: &Targets,
) -> Result<Option<Assembly>> {
    let from = p.origin + a.bases.len() as i64;
    let to = q.origin;
    if to <= from {
        let overlap = (from - to) as usize;
        if overlap + 40 >= a.bases.len().min(b.bases.len())
            || a.bases[a.bases.len() - overlap..]
                .iter()
                .zip(&b.bases)
                .filter(|(x, y)| x != y)
                .count()
                > overlap / 20
        {
            return Ok(None);
        }
        return Ok(Some(join(a, b, 0, &[], overlap)));
    }
    let (lo, hi) = if p.reverse { (-to, -from) } else { (from, to) };
    let Some((name, len)) = targets.short_target(p.tid) else {
        return Ok(None);
    };
    if lo < 0 || hi as usize > len {
        return Ok(None);
    }
    let mut seq = targets.fetch(name, lo as usize..hi as usize)?;
    if p.reverse {
        revcomp_in_place(&mut seq);
    }
    Ok(Some(join(a, b, 0, &seq, 0)))
}

/// Infer the origin of a partial mate contig from a long aligned tract.
/// Its reference coordinate can be negative in reverse orientation.
/// Ignore low-complexity tracts made entirely of a poly-A/T tail.
fn mate_origin(path: &Path, seq: &[u8], origin: i64, left: bool) -> Option<(i64, usize)> {
    let (mut q, mut t) = (0, 0);
    let mut start = 0;
    let mut diff = 0;
    let mut best = None;
    for &run in &path.0 {
        if run.paired() {
            diff += usize::from(run.op == Op::Diff) * run.len;
        } else {
            let span = q - start;
            if span > 50
                && diff * 20 <= span
                && (if left {
                    seq.len() - q <= 35
                } else {
                    start <= 35
                })
                && seq[start..q]
                    .windows(2)
                    .filter(|v| v[0] != v[1])
                    .take(10)
                    .count()
                    == 10
                && best.is_none_or(|(_, n)| span > n)
            {
                best = Some((origin + t as i64 - q as i64, span));
            }
            diff = 0;
            start = q + run.query();
        }
        q += run.query();
        t += run.target();
    }
    best
}

/// Upstream SRS_get_BP_from_tran_based_ins realigns the opposite
/// contig within a 10 kb window when mate placements do not pair up.
/// Batch all opposite tracts against the same oriented donor window.
fn relocate(
    choices: &[(&Assembly, Projection)],
    targets: &Targets,
    preset: Preset,
    aligner: &mut Aligner,
) -> Result<Option<Assembly>> {
    let Some(&(anchor, p)) = choices.iter().max_by_key(|(_, p)| p.support) else {
        return Ok(None);
    };
    if p.support < 2 || !choices.iter().any(|(_, q)| p.left != q.left) {
        return Ok(None);
    }
    let Some((name, n)) = targets.short_target(p.tid) else {
        return Ok(None);
    };
    let Ok(reference_len) = targets.len_of(name) else {
        return Ok(None);
    };
    let n = reference_len.min(n) as i64;
    let m = anchor.bases.len() as i64;
    let (u, v) = if p.left {
        (p.origin - m, p.origin + 10000)
    } else {
        (p.origin - 10000, p.origin + m)
    };
    let (lo, hi) = if p.reverse { (-v, -u) } else { (u, v) };
    let (lo, hi) = (lo.max(0), hi.min(n));
    if lo >= hi || hi - lo > 20_000 {
        return Ok(None);
    }
    let mut source = targets.fetch(name, lo as usize..hi as usize)?;
    let origin = if p.reverse {
        revcomp_in_place(&mut source);
        -hi
    } else {
        lo
    };
    let mut seen = vec![];
    let mut candidates = vec![];
    for &(mate, q) in choices {
        if q.left == p.left
            || mate.bases.len() > 10_000
            || seen.iter().any(|&x| std::ptr::eq(x, mate))
        {
            continue;
        }
        seen.push(mate);
        let mut path = aligner
            .align(&mate.bases, &source, preset.scoring(), 20_000, 20_000)?
            .path;
        // Flush a terminal paired run without treating it as real data.
        path.0.push(crate::alignment::Run {
            op: Op::Del,
            len: 0,
        });
        let Some((new_origin, span)) = mate_origin(&path, &mate.bases, origin, q.left) else {
            continue;
        };
        let moved = Projection {
            tid: p.tid,
            reverse: p.reverse,
            origin: new_origin,
            ..q
        };
        let (a, b, l, r) = if p.left {
            (anchor, mate, p, moved)
        } else {
            (mate, anchor, moved, p)
        };
        if (20..=10_000).contains(&(r.origin - l.origin)) {
            candidates.push((span, a, b, l, r));
        }
    }
    candidates.sort_by_key(|c| std::cmp::Reverse(c.0));
    for (span, a, b, l, r) in candidates {
        if let Some(joined) = bridge(a, b, l, r, targets)? {
            tracing::trace!(
                ?l,
                ?r,
                span,
                length = joined.bases.len(),
                "relocated remote insertion"
            );
            return Ok(Some(joined));
        }
    }
    Ok(None)
}

/// Rank compatible donor pairs by their weaker end, then total support.
/// Only if no pair bridges the gap, realign opposite contigs at the donor.
pub(in crate::call::srs) fn remote(
    assemblies: &[Assembly],
    reads: &[Fragment],
    targets: &Targets,
    preset: Preset,
    aligner: &mut Aligner,
) -> Result<Option<Assembly>> {
    // One end may have more hits on a similar repeat elsewhere. Resolve
    // the pair on one oriented source *before* ranking individual hits.
    let choices = assemblies
        .iter()
        .flat_map(|a| projections(a, reads).into_iter().map(move |p| (a, p)))
        .collect::<Vec<_>>();
    let mut pairs = vec![];
    for &(a, p) in &choices {
        if !p.left {
            continue;
        }
        for &(b, q) in &choices {
            if q.left
                || p.tid != q.tid
                || p.reverse != q.reverse
                || !(20..=10_000).contains(&(q.origin - p.origin))
            {
                continue;
            }
            if p.support.min(q.support) < 2 {
                continue;
            }
            pairs.push((a, b, p, q));
        }
    }
    pairs.sort_by_key(|(_, _, p, q)| {
        std::cmp::Reverse((p.support.min(q.support), p.support + q.support))
    });
    for (a, b, p, q) in pairs {
        if let Some(joined) = bridge(a, b, p, q, targets)? {
            tracing::trace!(
                ?p,
                ?q,
                length = joined.bases.len(),
                "joined remote insertion"
            );
            return Ok(Some(joined));
        }
    }
    relocate(&choices, targets, preset, aligner)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn donor_tract_must_reach_the_correct_end() {
        let seq = b"AGTC".repeat(55);
        let mut path = Path::default();
        path.push(Op::Ins, 120);
        path.push(Op::Del, 500);
        path.push(Op::Match, 80);
        path.push(Op::Diff, 1);
        path.push(Op::Match, 19);
        path.push(Op::Del, 120);
        assert_eq!(mate_origin(&path, &seq, -1000, true), Some((-620, 100)));
        assert_eq!(mate_origin(&path, &seq, -1000, false), None);
        assert_eq!(mate_origin(&path, &[b'A'; 220], 0, true), None);
    }
}
