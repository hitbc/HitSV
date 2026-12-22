//! Existing short-read INV and interchromosomal BND calling. Independent of
//! the INFO-only classification pass applied to completed calls.
use super::super::input::Targets;
use super::super::variant::{Genotype, Support, Variant, VariantKind};
use super::{
    greedy,
    reads::Segment,
    signal::{Kind, Pair, Span, combine_duplicates},
};
use crate::{
    alignment::{Aligner, Op, Preset},
    dna::revcomp,
    stats::Stats,
};
use anyhow::Result;
use std::ops::Range;

fn support(
    seg: &Segment,
    stats: &Stats,
    local: Span,
    remote: Span,
    forward: bool,
    mate_forward: bool,
) -> Support {
    let (p, q) = (local.mid(), remote.mid());
    let w = stats.max_insert;
    let n = stats.analysis_read_length;
    let mut s = Support::default();
    let margin = w.saturating_sub(n);
    let inner = margin.saturating_sub(n);
    let near = |x, bp: usize| (bp.saturating_sub(margin)..=bp + inner).contains(&x);
    for r in seg.overlap(p.saturating_sub(w)..p + 2 * n) {
        if r.reverse() == forward {
            continue;
        }
        let Some((mtid, mpos)) = r.mate() else {
            continue;
        };
        let x = if forward { r.pos + r.len() } else { r.pos };
        let y = if forward { mpos + r.len() } else { mpos };
        if mtid == remote.tid
            && near(y, q)
            && r.mate_reverse() != mate_forward
            && !(seg.tid == mtid && near(x, q) && x > y)
        {
            s.alternate += 1; // Mate position and strand fit the proposed junction.
        }
        let z = if forward { mpos } else { mpos + r.len() };
        if mtid == seg.tid
            && r.mate_reverse() == forward
            && near(x, p)
            && near(z, p)
            && (if forward {
                x <= p && p <= z
            } else {
                z <= p && p <= x
            })
        {
            s.reference += 1; // The pair spans the unbroken local reference.
        }
    }
    s
}

// A signal peak is an interbase estimate. Refine both cuts together when
// independent soft clips support the same unique remote junction. Never use
// one end of a discordant pair to decide an exact coordinate on its own.
fn split_cuts(
    seg: &Segment,
    local: Span,
    remote: Span,
    fw: bool,
    name: &str,
    targets: &Targets,
) -> Result<Option<(usize, usize)>> {
    const K: usize = 23;
    let Ok(length) = targets.len_of(name) else {
        return Ok(None);
    };
    let start = remote.lo.saturating_sub(K);
    let end = (remote.hi + K).min(length);
    if start >= end {
        return Ok(None);
    }
    let region = targets.fetch(name, start..end)?;
    let mut points = std::collections::BTreeMap::<_, std::collections::BTreeSet<_>>::new();
    for read in seg.overlap(local.lo.saturating_sub(1)..local.hi + 1) {
        if read.mapq < 20 || read.middle() < K {
            continue;
        }
        let seq = seg.seq(read);
        let (cut, word) = if fw && read.right() >= K {
            let i = seq.len() - read.right();
            (read.end, &seq[i..i + K])
        } else if !fw && read.left() >= K {
            (read.pos, &seq[read.left() - K..read.left()])
        } else {
            continue;
        };
        if !(local.lo..=local.hi).contains(&cut) || word.contains(&b'N') {
            continue;
        }
        let mut hits = region.windows(K).enumerate().filter(|(_, k)| *k == word);
        let Some((offset, _)) = hits.next() else {
            continue;
        };
        if hits.next().is_some() {
            continue;
        }
        let target = start + offset + if fw { 0 } else { K };
        if (remote.lo..=remote.hi).contains(&target) {
            points
                .entry((cut, target))
                .or_default()
                .insert((read.start(), read.reverse()));
        }
    }
    let mut best = None;
    let mut counts = (0, 0);
    for (pair, starts) in points {
        if starts.len() > counts.0 {
            best = Some(pair);
            counts = (starts.len(), counts.0);
        } else {
            counts.1 = counts.1.max(starts.len());
        }
    }
    Ok(best.filter(|_| counts.0 >= 2 && counts.0 > counts.1))
}

fn breakend(
    seg: &Segment,
    stats: &Stats,
    pair: Pair,
    genome: &[u8],
    targets: &Targets,
) -> Result<Option<Variant>> {
    let (a, b, fw) = if pair.a.tid == seg.tid {
        (pair.a, pair.b, true)
    } else {
        (pair.b, pair.a, false)
    };
    if !seg.normal_depth(a) {
        return Ok(None);
    }
    let Some((other, n)) = targets.short_target(b.tid) else {
        return Ok(None);
    };
    let s = support(seg, stats, a, b, fw, !fw);
    if s.alternate < 3 || s.alternate * 6 <= s.reference {
        return Ok(None);
    }
    let (p, q) = split_cuts(seg, a, b, fw, other, targets)?.unwrap_or((a.mid(), b.mid()));
    // VCF retains the last base of the left segment and the first of
    // the right segment. Both ALT and POS are one-based on disk.
    if p == 0 || q == 0 {
        return Ok(None);
    }
    let (pos, target) = if fw { (p - 1, q) } else { (p, q - 1) };
    if pos >= genome.len() || target >= n {
        return Ok(None);
    }
    let gt = if s.alternate >= s.reference * 3 {
        Genotype::Alt
    } else {
        Genotype::Het
    };
    let base = genome[pos] as char;
    let mate = target + 1;
    let alt = if fw {
        format!("{base}[{other}:{mate}[")
    } else {
        format!("]{other}:{mate}]{base}")
    };
    let mut call = Variant::new(pos, vec![genome[pos]], alt.into_bytes(), (a.lo, a.hi));
    call.kind = VariantKind::Bnd("TRA");
    call.suggested = 0;
    call.short = Some(s);
    call.gt = gt;
    Ok(Some(call))
}

fn junction(
    aligner: &mut Aligner,
    contig: &[u8],
    left: &[u8],
    right: &[u8],
) -> Result<Option<(usize, usize, usize)>> {
    let mut target = left.to_vec();
    target.extend_from_slice(b"NNN");
    target.extend_from_slice(right);
    let aln = aligner.align(contig, &target, Preset::Asm5.scoring(), 2000, 2000)?;
    let (mut q, mut t) = (0usize, 0usize);
    for (i, op) in aln.path.0.iter().enumerate() {
        if op.op == Op::Del
            && t <= left.len()
            && t + op.len >= left.len() + 3
            && q >= 25
            && contig.len() - q >= 25
        {
            let matched = |ops: &[crate::alignment::Run]| {
                ops.iter()
                    .filter(|r| r.op == Op::Match)
                    .map(|r| r.len)
                    .sum::<usize>()
            };
            let n = matched(&aln.path.0[..i]).min(matched(&aln.path.0[i + 1..]));
            if n >= 25 {
                return Ok(Some((t, t + op.len - left.len() - 3, n)));
            }
        }
        q += op.query();
        t += op.target();
    }
    Ok(None)
}

/// Native short-read inversion detection. Assemble reads near the two
/// paired breakpoints and compare the second flank in reverse orientation.
/// This predates and runs independently of the INFO annotation pass.
fn inversion(
    seg: &Segment,
    stats: &Stats,
    pair: Pair,
    genome: &[u8],
    aligner: &mut Aligner,
) -> Result<Option<Variant>> {
    let (a, b) = (pair.a.mid(), pair.b.mid());
    if !(30..=50_000).contains(&b.saturating_sub(a)) {
        return Ok(None);
    }
    let window = |x: usize| x.saturating_sub(400)..(x + 400).min(genome.len());
    let (u, v) = (window(a), window(b));
    if u.is_empty() || v.is_empty() {
        return Ok(None);
    }
    let mut reads = vec![];
    let first = if u.end >= v.start {
        u.start..v.end
    } else {
        u.clone()
    };
    for range in [first, v.clone()] {
        for r in seg.overlap(range) {
            if reads.len() >= 1000 {
                return Ok(None);
            }
            reads.push(seg.fragment(r));
        }
        if u.end >= v.start {
            break;
        }
    }
    let (assembled, _) = greedy::assemble(&reads, 8);
    let left = &genome[u.clone()];
    let right = revcomp(&genome[v.clone()]);
    let mut best = [None; 2];
    for c in assembled {
        for seq in [&c.bases, &revcomp(&c.bases)] {
            for (i, (x, y)) in [(left, right.as_slice()), (right.as_slice(), left)]
                .into_iter()
                .enumerate()
            {
                let Some((l, r, score)) = junction(aligner, seq, x, y)? else {
                    continue;
                };
                let (p, q) = if i == 0 {
                    (u.start + l, v.end - r)
                } else {
                    (u.start + r, v.end - l)
                };
                if q > p && best[i].is_none_or(|(_, _, n)| score > n) {
                    best[i] = Some((p, q, score));
                }
            }
        }
    }
    let [Some((l1, r1, _)), Some((l2, r2, _))] = best else {
        return Ok(None);
    };
    let (d1, d2) = (r1 - l1, r2 - l2);
    if d1.abs_diff(d2) > 150 || 2 * d1.max(d2) > 3 * d1.min(d2) {
        return Ok(None);
    }
    let (lo, hi) = ((l1 + l2) / 2, (r1 + r2) / 2);
    if !(30..=50_000).contains(&(hi - lo)) {
        return Ok(None);
    }
    let point = |p| Span {
        tid: seg.tid,
        lo: p,
        hi: p,
    };
    let mut s = support(seg, stats, point(lo), point(hi), true, true);
    let back = support(seg, stats, point(hi), point(lo), false, false);
    s.alternate += back.alternate;
    s.reference += back.reference;
    if s.alternate < 2 || s.alternate * 4 < s.reference {
        return Ok(None);
    }
    let gt = if s.alternate > s.reference * 4 {
        Genotype::Alt
    } else {
        Genotype::Het
    };
    let (reference, alt) = if hi - lo > 2000 {
        (vec![genome[lo]], b"<INV>".to_vec())
    } else {
        (genome[lo..hi].to_vec(), revcomp(&genome[lo..hi]))
    };
    if reference == alt {
        return Ok(None);
    }
    let mut call = Variant::new(lo, reference, alt, (pair.a.lo, pair.b.hi));
    call.kind = VariantKind::Inv;
    call.suggested = (hi - lo) as i64;
    call.short = Some(s);
    call.gt = gt;
    Ok(Some(call))
}

pub(super) fn call(
    seg: &Segment,
    stats: &Stats,
    genome: &[u8],
    targets: &Targets,
    block: Range<usize>,
    aligner: &mut Aligner,
    out: &mut Vec<Variant>,
) -> Result<()> {
    let mut inv = vec![];
    for &p in &seg.pairs {
        if p.kind == Kind::Tra
            && let Some(v) = breakend(seg, stats, p, genome, targets)?
            && block.contains(&v.pos)
        {
            out.push(v);
        }
        if matches!(p.kind, Kind::InvForward | Kind::InvReverse)
            && seg.normal_depth(p.a)
            && seg.normal_depth(p.b)
        {
            inv.push(p);
        }
    }
    combine_duplicates(&mut inv);
    for p in inv {
        if let Some(v) = inversion(seg, stats, p, genome, aligner)?
            && block.contains(&v.pos)
        {
            let end = v.pos + v.suggested as usize;
            if !out.iter().any(|x| {
                x.length().unsigned_abs() >= 50 && x.pos < end && x.pos + x.reference.len() > v.pos
            }) {
                out.push(v);
            }
        }
    }
    Ok(())
}
