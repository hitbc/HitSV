//! Sparse chaining of unitig hits. Only query and target node indices
//! leave this module. Scores, diagonal buckets and traceback indices are
//! local to one assembly window and may be reused for the next read.
use super::{Fragment, Node, Target};

// HitSV ignores unitigs occurring more than 30 times on the target path.
// Count the last 200 original hit pairs, even when some were pruned.
const MAX_OCCURRENCES: usize = 30;
const LOOKBACK: usize = 200;

#[derive(Clone, Copy)]
pub(super) struct Link {
    pub(super) q: usize,
    pub(super) t: usize,
    score: i64,
    prev: Option<usize>,
}

/// A transition pays the square of the change in alignment diagonal.
/// The entire query can contribute at most query_len points. Grouping
/// hits in bins wider than sqrt(query_len - minimum) lets us skip all but
/// the current and neighboring bins without losing any qualifying chain.
struct Entry {
    link: Link,
    diagonal: i64,
    ordinal: usize,
    older: usize,
    prefix_max: i64,
}

#[derive(Default)]
struct History {
    links: Vec<Entry>,
    heads: Vec<usize>,
    shift: u32,
    offset: usize,
}

impl History {
    /// Reuse storage only within this window. Empty every bucket since
    /// an old head index could otherwise point into the next traceback.
    fn reset(&mut self, query: usize, target: usize, reach: usize) {
        self.shift = (reach + 1).next_power_of_two().trailing_zeros();
        self.offset = query;
        self.links.clear();
        self.heads.clear();
        self.heads
            .resize(((query + target) >> self.shift) + 3, usize::MAX);
    }
    fn bucket(&self, diagonal: i64) -> usize {
        1 + (((self.offset as i64 + diagonal) as usize) >> self.shift)
    }
    fn expired(&self, ordinal: usize) -> bool {
        self.links
            .last()
            .is_none_or(|x| x.ordinal + LOOKBACK < ordinal)
    }
    fn push(&mut self, link: Link, diagonal: i64, ordinal: usize) {
        let bin = self.bucket(diagonal);
        let older = std::mem::replace(&mut self.heads[bin], self.links.len());
        let prefix_max = self
            .links
            .get(older)
            .map_or(link.score, |x| x.prefix_max.max(link.score));
        self.links.push(Entry {
            link,
            diagonal,
            ordinal,
            older,
            prefix_max,
        });
    }
    fn extend(
        &self,
        q: usize,
        t: usize,
        diagonal: i64,
        ordinal: usize,
        mut peak: i64,
    ) -> (i64, Option<usize>) {
        let mut prev = None;
        let bin = self.bucket(diagonal);
        for &head in &self.heads[bin - 1..=bin + 1] {
            let mut k = head;
            while k != usize::MAX {
                let y = &self.links[k];
                // Same-query hits still consume positions in the original
                // 200-hit window. Equal scores keep the most recent usable
                // predecessor, or the original start when there is no gain.
                let wins_tie = prev.is_some_and(|p| k > p);
                if y.ordinal + LOOKBACK < ordinal
                    || y.prefix_max < peak
                    || (y.prefix_max == peak && !wins_tie)
                {
                    break;
                }
                if y.link.q < q && y.link.t < t && y.link.score >= peak {
                    let delta = diagonal - y.diagonal;
                    let score = y.link.score - delta * delta;
                    if score > peak || (score == peak && wins_tie) {
                        peak = score;
                        prev = Some(k);
                    }
                }
                k = y.older;
            }
        }
        (peak, prev)
    }
}

#[derive(Default)]
pub(super) struct Scratch {
    history: History,
    chain: Vec<Link>,
}

impl Target {
    /// Score a query against this candidate path and return the best chain.
    /// A clipped end has no terminal penalty. A complete end pays the
    /// squared length of the longer unanchored suffix or prefix.
    pub(super) fn chain<'a>(
        &self,
        q: &[Node],
        r: &Fragment,
        min_score: i64,
        scratch: &'a mut Scratch,
    ) -> Option<(i64, &'a [Link])> {
        // At most one match can be credited per query k-mer position.
        // Even a perfect chain cannot pay for a larger terminal penalty.
        let max_cost = i64::try_from(r.seq.len()).ok()?.checked_sub(min_score)?;
        if max_cost < 0 {
            return None;
        }
        let reach = max_cost.isqrt() as usize;
        let mut until = q.len();
        if r.full_right {
            // End positions in a path are monotone. Only the last occurrence
            // of a unitig needs to be checked for the right-hand bound.
            until = q
                .iter()
                .enumerate()
                .rev()
                .take_while(|(_, node)| r.seq.len() - node.end <= reach)
                .find_map(|(j, node)| {
                    let hits = self.index.get(&node.uid)?;
                    if hits.len() > MAX_OCCURRENCES {
                        return None;
                    }
                    let t = &self.path[*hits.last()?];
                    (self.size - t.offset - (t.end - t.begin) <= reach).then_some(j + 1)
                })?;
        }
        let Scratch { history, chain } = scratch;
        history.reset(r.seq.len(), self.size, reach);
        chain.clear();
        let mut best = None;
        let mut high = min_score;
        let mut ordinal = 0;
        for (j, node) in q[..until].iter().enumerate() {
            let Some(hits) = self.index.get(&node.uid) else {
                continue;
            };
            if hits.len() > MAX_OCCURRENCES {
                continue;
            }
            let remaining = (r.seq.len() - node.end) as i64;
            let matches = node.matches as i64;
            for &i in hits {
                if r.full_left && node.begin > reach && history.expired(ordinal) {
                    break;
                }
                let t = &self.path[i];
                let begin = if r.full_left {
                    t.offset.max(node.begin) as i64
                } else {
                    0
                };
                let diagonal = t.offset as i64 - node.begin as i64;
                let start = (-(begin * begin)).max(high - remaining - matches - 1);
                let (peak, prev) = history.extend(j, i, diagonal, ordinal, start);
                let score = peak + matches;
                if score + remaining >= high {
                    let end = if r.full_right {
                        (r.seq.len() - node.end).max(self.size - t.offset - (t.end - t.begin))
                            as i64
                    } else {
                        0
                    };
                    let final_score = score - end * end;
                    if final_score > high || (final_score == high && best.is_none()) {
                        high = final_score;
                        best = Some(history.links.len());
                    }
                    history.push(
                        Link {
                            q: j,
                            t: i,
                            score,
                            prev,
                        },
                        diagonal,
                        ordinal,
                    );
                }
                ordinal += 1;
            }
            if r.full_left && node.begin > reach && history.expired(ordinal) {
                break;
            }
        }
        let mut i = best?;
        loop {
            let link = history.links[i].link;
            chain.push(link);
            let Some(prev) = link.prev else { break };
            i = prev;
        }
        chain.reverse();
        Some((high, chain))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna::Generator;
    use rustc_hash::FxHashMap;
    #[test]
    fn history_keeps_newest_equal_predecessor_across_bins_and_expires_by_hit() {
        let mut h = History::default();
        h.reset(32, 32, 7);
        // Diagonals -1 and 1 straddle a bin boundary. Equal net scores
        // prefer the later original hit, but never replace a tied start.
        let link = |q, score| Link {
            q,
            t: q,
            score,
            prev: None,
        };
        h.push(link(1, 15), -1, 0);
        h.push(link(2, 15), 1, 10);
        assert_eq!(h.extend(3, 3, 0, 15, 0), (14, Some(1)));
        assert_eq!(h.extend(3, 3, 0, 15, 14), (14, None));
        assert_eq!(h.extend(3, 3, 0, 210, 0), (14, Some(1)));
        assert_eq!(h.extend(3, 3, 0, 211, 0), (0, None));
        assert!(h.expired(211));
        h.push(link(3, 25), 0, 212);
        assert_eq!(h.extend(3, 4, 0, 213, 0), (0, None));
        assert_eq!(h.extend(4, 3, 0, 213, 0), (0, None));
    }
    impl Target {
        fn chain_reference(
            &self,
            q: &[Node],
            r: &Fragment,
            min_score: i64,
        ) -> Option<(i64, Vec<Link>)> {
            let mut links: Vec<Link> = Vec::new();
            let mut best = None;
            let mut high = min_score;
            for (j, node) in q.iter().enumerate() {
                let Some(hits) = self.index.get(&node.uid) else {
                    continue;
                };
                if hits.len() > 30 {
                    continue;
                }
                for &i in hits {
                    let t = &self.path[i];
                    let begin = if r.full_left {
                        t.offset.max(node.begin) as i64
                    } else {
                        0
                    };
                    let mut x = Link {
                        q: j,
                        t: i,
                        score: node.matches as i64 - begin * begin,
                        prev: None,
                    };
                    for (k, y) in links.iter().enumerate().rev().take(200) {
                        if y.t >= i || y.q >= j {
                            continue;
                        }
                        let delta = (t.offset - self.path[y.t].offset) as i64
                            - (node.begin - q[y.q].begin) as i64;
                        let score = y.score + node.matches as i64 - delta * delta;
                        if score > x.score {
                            x.score = score;
                            x.prev = Some(k);
                        }
                    }
                    let end = if r.full_right {
                        (r.seq.len() - node.end).max(self.size - t.offset - (t.end - t.begin))
                            as i64
                    } else {
                        0
                    };
                    let score = x.score - end * end;
                    if score > high || (score == high && best.is_none()) {
                        high = score;
                        best = Some(links.len());
                    }
                    links.push(x);
                }
            }
            let mut chain = vec![];
            let mut i = best?;
            loop {
                chain.push(links[i]);
                let Some(prev) = links[i].prev else { break };
                i = prev;
            }
            chain.reverse();
            Some((high, chain))
        }
    }

    fn nodes(seed: &mut Generator, n: usize, symbols: usize) -> Vec<Node> {
        let mut pos = 0;
        (0..n)
            .map(|i| {
                let uid = (seed.advance() as usize) % symbols;
                let matches = 1 + (seed.advance() as usize) % 17;
                let begin = pos;
                let end = pos + matches;
                let gap = if i % 9 == 0 {
                    (seed.advance() as usize) % 5
                } else {
                    0
                };
                pos = end + gap;
                Node {
                    uid,
                    read: 0,
                    begin,
                    end,
                    u_start: 0,
                    u_end: matches,
                    matches,
                    gap,
                    offset: begin,
                }
            })
            .collect()
    }

    fn target(path: Vec<Node>) -> Target {
        let mut index: FxHashMap<usize, Vec<usize>> = FxHashMap::default();
        for (i, n) in path.iter().enumerate() {
            index.entry(n.uid).or_default().push(i);
        }
        let size = path.last().map_or(0, |x| x.end + x.gap);
        Target {
            path,
            index,
            size,
            mode: 0,
            best: vec![],
            supporting: vec![],
        }
    }

    #[test]
    fn bounded_chaining_preserves_scores_and_ties() {
        let mut seed = Generator(270);
        let mut scratch = Scratch::default();
        for trial in 0..120 {
            let symbols = [3, 8, 32, 71][trial % 4];
            let n = [4, 32, 79, 120, 160][trial % 5];
            let q = nodes(&mut seed, n, symbols);
            let last = q.last().unwrap();
            let mut path = if trial % 3 == 0 {
                q.clone()
            } else {
                nodes(&mut seed, n + trial % 5, symbols)
            };
            if trial % 3 == 0 && n > 4 {
                path[2].uid += 2
            }
            let t = target(path);
            for flag in 0..4 {
                let r = Fragment {
                    seq: vec![b'A'; last.end + last.gap + 19],
                    mapq: 60,
                    full_left: flag & 1 != 0,
                    full_right: flag & 2 != 0,
                    clip_left: 0,
                    clip_right: 0,
                };
                let min = if trial % 2 == 0 { 100 } else { -300 };
                let flatten = |(score, path): (i64, Vec<Link>)| {
                    (
                        score,
                        path.iter().map(|l| (l.q, l.t, l.score)).collect::<Vec<_>>(),
                    )
                };
                assert_eq!(
                    t.chain(&q, &r, min, &mut scratch)
                        .map(|(s, c)| flatten((s, c.to_vec()))),
                    t.chain_reference(&q, &r, min).map(flatten),
                    "trial={trial} flags={flag}"
                );
            }
        }
    }
}
