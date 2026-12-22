//! Map reads to compacted graph paths. Sparse chaining scores shared unitigs
//! with HitSV's quadratic diagonal penalty and bounded predecessor search.
mod chain;
use super::{graph::Graph, signal::Fragment};
use chain::{Link, Scratch};
use rustc_hash::{FxHashMap, FxHashSet};
use std::cmp::Reverse;

#[derive(Clone, Debug)]
struct Node {
    uid: usize,
    read: usize,
    begin: usize,
    end: usize,
    u_start: usize,
    u_end: usize,
    matches: usize,
    gap: usize,
    offset: usize,
}

impl Node {
    fn span(&self) -> usize {
        self.end - self.begin + self.gap
    }
    fn incomplete(&self, g: &Graph) -> bool {
        self.gap != 0 || self.u_start != 0 || self.u_end != g.len(self.uid)
    }
}

/// Project consecutive read k-mers onto compacted unitigs. Node endpoints
/// count k-mer starts. The extra k-1 bases are added once at reconstruction.
fn thread(g: &Graph, read: usize, seq: &[u8]) -> Vec<Node> {
    let mut path: Vec<Node> = vec![];
    for (p, u, j) in g.matches(seq) {
        if let Some(last) = path.last_mut() {
            if last.uid == u
                && last.u_end <= j
                && (j - last.u_end).abs_diff(p - last.end) <= 50
                && p - last.begin - last.matches <= g.len(u) * 2
            {
                last.u_end = j + 1;
                last.end = p + 1;
                last.matches += 1;
                continue;
            }
            last.gap = p - last.end;
        }
        path.push(Node {
            uid: u,
            read,
            begin: p,
            end: p + 1,
            u_start: j,
            u_end: j + 1,
            matches: 1,
            gap: 0,
            offset: p,
        });
    }
    if let Some(last) = path.last_mut() {
        last.gap = seq.len() + 1 - g.k - last.end;
    }
    path
}

struct Target {
    path: Vec<Node>,
    index: FxHashMap<usize, Vec<usize>>,
    size: usize,
    mode: u8,
    best: Vec<usize>,
    supporting: Vec<usize>,
}
fn mode(r: &Fragment) -> u8 {
    u8::from(!r.full_right && r.clip_right > 0) + 2 * u8::from(!r.full_left && r.clip_left > 0)
}

type Branch = (usize, usize, usize);
#[derive(Default)]
struct Branches {
    seen: FxHashMap<Branch, usize>,
    confirmed: FxHashSet<Branch>,
}

impl Target {
    fn index(&mut self, g: &Graph) {
        self.index.clear();
        self.size = 0;
        for (i, n) in self.path.iter_mut().enumerate() {
            n.offset = self.size;
            self.size += n.span();
            if g.len(n.uid) >= 3 && n.gap * 4 < n.matches {
                self.index.entry(n.uid).or_default().push(i);
            }
        }
    }

    /// Reconcile anchored blocks without changing the target on rejection.
    /// Reject differences over 20 bases covering at least a fifth of the block.
    /// Repetitive branches require confirmation across independent fragments.
    fn absorb(
        &mut self,
        g: &Graph,
        q: &[Node],
        r: &Fragment,
        chain: &[Link],
        branches: &mut Branches,
    ) -> bool {
        let mut edits = vec![];
        let mut long = vec![];
        for (i, anchor) in chain.iter().enumerate() {
            let (t_end, q_end) = chain
                .get(i + 1)
                .map_or((self.path.len(), q.len()), |z| (z.t, z.q));
            let a = &self.path[anchor.t..t_end];
            let b = &q[anchor.q..q_end];
            let a_gap = a.iter().any(|n| n.incomplete(g));
            let b_gap = b.iter().any(|n| n.incomplete(g));
            if a_gap && !b_gap && (r.full_right || i + 1 < chain.len()) {
                edits.push((anchor.t..t_end, anchor.q..q_end));
            }
            if self.mode != 0 && (i == 0 || i + 1 == chain.len()) {
                continue;
            }
            let al = a.iter().map(Node::span).sum::<usize>();
            let bl = b.iter().map(Node::span).sum::<usize>();
            let diff = al.abs_diff(bl);
            if diff > 20 && diff * 5 >= al.max(bl) {
                return false;
            }
            if a_gap
                || b_gap
                || !a
                    .iter()
                    .zip(b)
                    .any(|(x, y)| x.uid != y.uid && x.matches.max(y.matches) >= 3)
            {
                continue;
            }
            let compact = |v: &[Node]| {
                let mut bases = Vec::new();
                for (i, n) in v.iter().enumerate() {
                    let from = if i == 0 { 0 } else { g.k - 1 };
                    bases.extend_from_slice(&g.units[n.uid].bases[from..]);
                }
                bases.dedup();
                bases
            };
            if compact(a) == compact(b) {
                continue;
            }
            let key = (b[0].uid, b.len(), a.len());
            if branches.confirmed.contains(&key) {
                return false;
            }
            if a.len() + b.len() > 7 {
                long.push(key);
            } else if a.iter().chain(b).all(|n| n.matches >= 5) {
                return false;
            }
        }
        for key in long {
            *branches.seen.entry(key).or_default() += 1;
        }
        if !edits.is_empty() {
            for (dst, src) in edits.into_iter().rev() {
                self.path.splice(dst, q[src].iter().cloned());
            }
            self.index(g);
        }
        true
    }
    /// Spell the unitig path, copying missing links from the assigned
    /// read. Count a path only with full-span support and mean MAPQ >= 6
    /// over fragments that are anchored on at least one side.
    fn finish(self, g: &Graph, reads: &[Fragment], skip_low: bool) -> Haplotype {
        let mut bases = Vec::with_capacity(self.size + g.k);
        let mut masked = vec![];
        let mut prev = None;
        for n in &self.path {
            let unit = &g.units[n.uid];
            let start = bases.len();
            if prev.is_none() {
                bases.extend_from_slice(&unit.bases[..g.k - 1]);
            }
            let lo = if prev == Some(n.read) { n.u_start } else { 0 };
            bases.extend_from_slice(&unit.bases[g.k - 1 + lo..g.k - 1 + n.u_end]);
            if n.gap != 0 {
                let p = n.end + g.k - 1;
                bases.extend_from_slice(&reads[n.read].seq[p..p + n.gap]);
            }
            if skip_low && (n.gap != 0 || unit.depth_one) {
                masked.push(start..bases.len());
            }
            prev = Some(n.read);
        }
        let mut full = 0;
        let mut left = 0;
        let mut right = 0;
        let mut mapq = 0;
        let mut assessed = 0;
        for &i in &self.best {
            let r = &reads[i];
            // contig_basic_count leaves doubly clipped fragments out of
            // both the support and the average mapping quality.
            if mode(r) == 3 {
                continue;
            }
            assessed += 1;
            full += usize::from(r.full_left && r.full_right);
            left += usize::from(mode(r) == 2);
            right += usize::from(mode(r) == 1);
            mapq += r.mapq as usize;
        }
        let support = if full == 0 || mapq < assessed * 6 {
            0
        } else {
            full + left + right
        };
        let runs = bases.windows(2).filter(|w| w[0] != w[1]).count() + 1;
        Haplotype {
            bases,
            masked,
            support,
            mapping_margin: mapq as i64 - 6 * assessed as i64,
            full,
            left,
            right,
            runs,
            assigned: self.best,
            reads: self.supporting,
        }
    }
}

#[derive(Debug)]
pub struct Haplotype {
    pub bases: Vec<u8>,
    pub masked: Vec<std::ops::Range<usize>>,
    pub support: usize,
    // Sum of MAPQ minus six per read. Retain it to recheck the average after joining paths.
    pub mapping_margin: i64,
    pub full: usize,
    pub left: usize,
    pub right: usize,
    pub runs: usize,
    pub reads: Vec<usize>,
    /// Reads assigned to this target. The first target wins equal scores.
    pub assigned: Vec<usize>,
}

#[derive(Debug, PartialEq, Eq)]
enum Vote {
    New,
    Target(usize),
    Ambiguous,
}

/// Assign one support vote after threading a read onto all compatible paths.
/// In LRS_contig_candidate_generate a sole match wins even below zero.
/// With multiple matches C starts at -1 and requires a strict improvement.
/// Only ERR_PRONE can return negative chains. Such reads still participate
/// in path assembly, even if none of their placements deserves a vote.
fn choose_target(mut candidates: impl Iterator<Item = (usize, i64)>) -> Vote {
    let Some((mut best, mut high)) = candidates.next() else {
        return Vote::New;
    };
    let mut shared = false;
    for (j, score) in candidates {
        shared = true;
        if score > high {
            best = j;
            high = score;
        }
    }
    if shared && high < 0 {
        Vote::Ambiguous
    } else {
        Vote::Target(best)
    }
}

/// Start with spanning fragments, then prefer paths with more graph hits.
/// The second pass separates alternative branches supported by min_depth
/// fragments (at least two). Equal eligible scores keep the first target.
pub fn generate(g: &Graph, reads: &[Fragment], min_depth: usize, noisy: bool) -> Vec<Haplotype> {
    let paths: Vec<_> = reads
        .iter()
        .enumerate()
        .map(|(i, r)| thread(g, i, &r.seq))
        .collect();
    let mut order: Vec<usize> = (0..reads.len())
        .filter(|&i| !paths[i].is_empty() && mode(&reads[i]) != 3)
        .collect();
    order.sort_by_cached_key(|&i| {
        Reverse((
            reads[i].full_left && reads[i].full_right,
            paths[i].iter().map(|n| n.matches).sum::<usize>(),
        ))
    });
    let mut targets: Vec<Target> = vec![];
    let mut branches = Branches::default();
    let mut scratch = Scratch::default();
    // ERR_PRONE permits a negative net score to tolerate larger gap penalties.
    let min_score = if noisy { -300 } else { 100 };
    for pass in 0..2 {
        targets.clear();
        for &i in &order {
            let r = &reads[i];
            let accepted = targets.iter_mut().enumerate().filter_map(|(j, t)| {
                if t.mode != mode(r) {
                    return None;
                }
                let (score, chain) = t.chain(&paths[i], r, min_score, &mut scratch)?;
                if !t.absorb(g, &paths[i], r, chain, &mut branches) {
                    return None;
                }
                t.supporting.push(i);
                Some((j, score))
            });
            match choose_target(accepted) {
                Vote::Target(j) => targets[j].best.push(i),
                Vote::Ambiguous => {}
                Vote::New => {
                    let mut t = Target {
                        path: paths[i].clone(),
                        index: FxHashMap::default(),
                        size: 0,
                        mode: mode(r),
                        best: vec![i],
                        supporting: vec![i],
                    };
                    t.index(g);
                    targets.push(t);
                }
            }
        }
        if pass == 1 {
            break;
        }
        branches.confirmed.extend(
            branches
                .seen
                .iter()
                .filter_map(|(&b, &n)| (n >= min_depth.max(2)).then_some(b)),
        );
        if branches.confirmed.is_empty() {
            break;
        }
    }
    targets
        .into_iter()
        .map(|t| t.finish(g, reads, noisy && reads.len() > 2))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::{Vote, choose_target};

    #[test]
    fn unique_negative_chain_still_votes_but_shared_negative_chains_do_not() {
        let vote = |hits: &[(usize, i64)]| choose_target(hits.iter().copied());
        assert_eq!(vote(&[]), Vote::New);
        assert_eq!(vote(&[(3, -300)]), Vote::Target(3));
        assert_eq!(vote(&[(0, -4), (2, -1)]), Vote::Ambiguous);
        assert_eq!(vote(&[(0, -4), (2, 0), (4, 0)]), Vote::Target(2));
        assert_eq!(vote(&[(1, 100), (3, 100), (5, 200)]), Vote::Target(5));
        assert_eq!(vote(&[(1, 100), (3, 100)]), Vote::Target(1));
    }
}
