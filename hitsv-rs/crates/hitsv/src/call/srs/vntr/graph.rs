//! Strand-specific compacted de Bruijn graph for k=60..120.
//! Long keys borrow their original slices, preserving all bases of every k-mer.
use rustc_hash::FxHashMap;
use std::collections::BTreeMap;

#[derive(Default)]
struct Count {
    depth: u32,
    reference: Option<usize>,
    repeated: bool,
    // The previous exact word plus one nucleotide determines the next
    // word. u32::MAX means uncached. Larger IDs always take the hash path.
    next: [u32; 4],
}
#[derive(Default)]
struct Node<'a> {
    word: &'a [u8],
    depth: u32,
    reference: Option<usize>,
    incoming: usize,
    outgoing: Vec<(usize, u32)>,
}

pub struct Unit {
    pub bases: Vec<u8>,
    pub anchor: Option<usize>,
    pub head: f64,
    pub tail: f64,
    pub edges: Vec<(usize, u32)>,
}
pub struct Graph {
    pub units: Vec<Unit>,
    pub k: usize,
    /// Collision-free read paths, including repeated visits to a unitig.
    links: FxHashMap<Vec<usize>, u32>,
}

pub(super) fn valid_windows(seq: &[u8], k: usize) -> impl Iterator<Item = (usize, &[u8])> {
    let mut matched = 0;
    seq.iter().enumerate().filter_map(move |(i, base)| {
        if crate::dna::word_code(*base) == 4 {
            matched = 0;
            return None;
        }
        matched += 1;
        (matched >= k).then(|| (i + 1 - k, &seq[i + 1 - k..=i]))
    })
}

/// Collapse one-in, one-out stretches while retaining depth along
/// each unitig. Preserve a reference anchor only for consecutive
/// coordinates and revisit components lacking a natural start.
fn compact(nodes: &[Node<'_>], k: usize) -> (Graph, Vec<usize>) {
    let mut location = vec![usize::MAX; nodes.len()];
    let mut ends = Vec::new();
    let mut units = Vec::new();
    let mut start = vec![true; nodes.len()];
    for node in nodes {
        if let &[(to, _)] = node.outgoing.as_slice()
            && nodes[to].incoming == 1
            && matches!(
                (node.reference, nodes[to].reference),
                (None, None) | (Some(_), Some(_))
            )
            && node
                .reference
                .is_none_or(|p| nodes[to].reference == Some(p + 1))
        {
            start[to] = false;
        }
    }
    let first = (0..nodes.len()).filter(|&x| start[x]);
    for i in first.chain(0..nodes.len()) {
        if location[i] != usize::MAX {
            continue;
        }
        let mut bases = nodes[i].word[..k - 1].to_vec();
        let mut at = i;
        let mut counts = vec![];
        let mut anchor = nodes[i].reference;
        loop {
            let n = &nodes[at];
            location[at] = units.len();
            if n.reference != anchor.map(|p| p + counts.len()) {
                anchor = None;
            }
            bases.push(n.word[k - 1]);
            counts.push(n.depth);
            let &[(to, _)] = n.outgoing.as_slice() else {
                break;
            };
            if start[to] || location[to] != usize::MAX {
                break;
            }
            at = to;
        }
        let n = counts.len().min(20);
        let avg = |depth: &[u32]| depth.iter().map(|&x| x as f64).sum::<f64>() / n as f64;
        let head = avg(&counts[..n]);
        let tail = avg(&counts[counts.len() - n..]);
        // Key unitigs span 30 or more words and need mean read
        // depth >= 1, excluding the reference's own contribution.
        if counts.len() < 30
            || counts.iter().map(|&x| u64::from(x)).sum::<u64>() < counts.len() as u64
        {
            anchor = None;
        }
        units.push(Unit {
            bases,
            anchor,
            head,
            tail,
            edges: vec![],
        });
        ends.push(at);
    }
    for (unit, end) in units.iter_mut().zip(ends) {
        for &(to, n) in &nodes[end].outgoing {
            unit.edges.push((location[to], n));
        }
        unit.edges
            .sort_unstable_by_key(|&(to, n)| (std::cmp::Reverse(n), to));
    }
    // A unitig may occur once in the reference yet form a cycle on
    // the alternate haplotype. It remains traversable inside a route
    // but cannot anchor the start or end of a repeat expansion.
    let cyclic = super::super::cycles::members(units.len(), units.len(), |u| {
        units[u].edges.iter().map(|&(to, _)| to)
    });
    for (unit, repeated) in units.iter_mut().zip(cyclic) {
        if repeated {
            unit.anchor = None;
        }
    }
    (
        Graph {
            units,
            k,
            links: FxHashMap::default(),
        },
        location,
    )
}

// No valid word can have this index. Invalid windows, read boundaries and
// rejected low-depth words all interrupt a walk. Never join across them.
const BREAK: usize = usize::MAX;

/// Intern each valid word once per occurrence. The count table still uses
/// full sequence keys, including the leading bases of very long words.
/// Assign the final node IDs in the original table traversal order: IDs
/// break ties between equally supported outgoing edges.
fn index<'a>(
    reference: &'a [u8],
    sequences: &'a [Vec<u8>],
    k: usize,
) -> (Vec<Node<'a>>, Vec<usize>, usize) {
    let mut table = FxHashMap::<&[u8], usize>::default();
    let mut counts = Vec::<Count>::new();
    let mut walk = Vec::with_capacity(
        reference.len()
            + sequences
                .iter()
                .map(|r| r.len().saturating_sub(k) + 2)
                .sum::<usize>(),
    );
    let mut ref_end = 0;
    for (r, is_ref) in
        std::iter::once((reference, true)).chain(sequences.iter().map(|r| (r.as_slice(), false)))
    {
        let mut expected = None;
        let mut previous = BREAK;
        for (pos, word) in valid_windows(r, k) {
            if expected != Some(pos) {
                walk.push(BREAK);
                previous = BREAK;
            }
            expected = Some(pos + 1);
            // Valid consecutive windows share k-1 bases by construction.
            // A read boundary or an ambiguity forgets this transition.
            // Fall through to entry on a full table too, preserving the
            // original map growth and tie order for the final node IDs.
            let base = crate::dna::word_code(word[k - 1]) as usize;
            let known = if previous == BREAK {
                u32::MAX
            } else {
                counts[previous].next[base]
            };
            let slot = if known != u32::MAX && table.len() < table.capacity() {
                known as usize
            } else {
                let next = *table.entry(word).or_insert_with(|| {
                    let id = counts.len();
                    counts.push(Count {
                        next: [u32::MAX; 4],
                        ..Count::default()
                    });
                    id
                });
                if previous != BREAK {
                    counts[previous].next[base] = next.try_into().unwrap_or(u32::MAX);
                }
                next
            };
            previous = slot;
            let c = &mut counts[slot];
            if is_ref {
                c.repeated |= c.reference.replace(pos).is_some();
            } else {
                c.depth += 1;
            }
            walk.push(slot);
        }
        if is_ref {
            ref_end = walk.len();
        }
    }
    // Reference-only words survive compaction but contribute no read support.
    let mut compact_id = vec![BREAK; table.len()];
    let mut nodes = Vec::new();
    for (word, slot) in table {
        let count = &counts[slot];
        if count.depth < 3 && count.reference.is_none() {
            continue;
        }
        compact_id[slot] = nodes.len();
        nodes.push(Node {
            word,
            depth: count.depth,
            reference: count.reference.filter(|_| !count.repeated),
            ..Default::default()
        });
    }
    for id in &mut walk {
        if *id != BREAK {
            *id = compact_id[*id];
        }
    }
    (nodes, walk, ref_end)
}

/// Count adjacent words in read order before inserting reference-only edges.
fn connect(nodes: &mut [Node<'_>], walk: &[usize], weight: u32) {
    for adjacent in walk.windows(2) {
        let (from, to) = (adjacent[0], adjacent[1]);
        if from == BREAK || to == BREAK {
            continue;
        }
        let edges = &mut nodes[from].outgoing;
        if let Some((_, n)) = edges.iter_mut().find(|(j, _)| *j == to) {
            *n += weight;
        } else {
            edges.push((to, weight));
            nodes[to].incoming += 1;
        }
    }
}

impl Graph {
    pub fn build(reference: &[u8], sequences: &[Vec<u8>], k: usize) -> Self {
        let (mut nodes, walk, ref_end) = index(reference, sequences, k);
        let (reference, reads) = walk.split_at(ref_end);
        connect(&mut nodes, reads, 1);
        connect(&mut nodes, reference, 0);
        let (mut graph, location) = compact(&nodes, k);
        graph.link_reads(reads, &nodes, &location);
        graph
    }

    /// A repeated visit to a unitig is distinct from moving along it.
    /// Preserve loops and count all supported suffixes up to the link limit.
    fn link_reads(&mut self, reads: &[usize], nodes: &[Node<'_>], location: &[usize]) {
        let mut trace = Vec::new();
        let mut last = BREAK;
        for &id in reads {
            if id == BREAK {
                trace.clear();
                last = BREAK;
                continue;
            }
            let u = location[id];
            let restart = last == BREAK
                || trace.last() != Some(&u)
                || nodes[last].outgoing.len() != 1
                || nodes[id].incoming != 1
                || last == id;
            last = id;
            if !restart {
                continue;
            }
            trace.push(u);
            for len in 2..=trace.len().min(self.max_link()) {
                let link = &trace[trace.len() - len..];
                if let Some(n) = self.links.get_mut(link) {
                    *n += 1;
                } else {
                    self.links.insert(link.to_vec(), 1);
                }
            }
        }
    }

    fn max_link(&self) -> usize {
        if self.k <= 60 { 10 } else { 2 }
    }

    /// All adjacent edges need three observations. For k=60 apply the same
    /// minimum to a chain through fewer than 50 intervening k-mers.
    fn supports_suffix(&self, path: &[usize]) -> bool {
        let mut middle = 0;
        for n in 2..=path.len().min(self.max_link()) {
            if n > 2 {
                middle += self.units[path[path.len() + 1 - n]].bases.len() + 1 - self.k;
                if middle >= 50 {
                    break;
                }
            }
            if self
                .links
                .get(&path[path.len() - n..])
                .copied()
                .unwrap_or_default()
                < 3
            {
                return false;
            }
        }
        true
    }

    pub fn observed_links<'a>(&self, path: &'a [usize]) -> Vec<(&'a [usize], u32)> {
        let mut links = vec![];
        for n in 2..=self.max_link().min(path.len()) {
            for key in path.windows(n) {
                if let Some(&depth) = self.links.get(key)
                    && depth >= 3
                {
                    links.push((key, depth));
                }
            }
        }
        links
    }
    pub fn spell(&self, route: &[usize]) -> Vec<u8> {
        let mut seq = self.units[route[0]].bases.clone();
        for &id in &route[1..] {
            seq.extend_from_slice(&self.units[id].bases[self.k - 1..]);
        }
        seq
    }
    /// Traverse between unique key unitigs. Reduce the visit budget for
    /// tangled repeats, then retry unresolved components at the next k.
    pub fn paths(&self, from: usize, stops: &[bool]) -> (BTreeMap<usize, Vec<Vec<usize>>>, bool) {
        let mut complex = false;
        for limit in [13, 9, 5, 1] {
            let mut paths = BTreeMap::<usize, Vec<Vec<usize>>>::new();
            let mut stack = vec![vec![from]];
            let mut expanded = 0usize;
            let mut full = 0usize;
            let mut overflow = false;
            while let Some(mut route) = stack.pop() {
                let last = *route.last().unwrap();
                expanded += 1;
                if expanded > 30_000 || full > 120 || route.len() > 100 {
                    overflow = true;
                    break;
                }
                if last != from && stops[last] {
                    if self.units[last].anchor > self.units[from].anchor {
                        paths.entry(last).or_default().push(route);
                        full += 1;
                    }
                    continue;
                }
                for &(next, depth) in &self.units[last].edges {
                    if depth < 3
                        || next == from
                        || route.iter().filter(|&&n| n == next).count() >= limit
                    {
                        continue;
                    }
                    route.push(next);
                    if self.supports_suffix(&route) {
                        stack.push(route.clone());
                    }
                    route.pop();
                }
            }
            if !overflow {
                return (paths, complex);
            }
            complex = true;
        }
        (BTreeMap::new(), true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn cached_transitions_keep_the_full_slice_order_and_counts() {
        let mut seed = crate::dna::Generator(456);
        let mut random = |len| {
            (0..len)
                .map(|_| b"ACGT"[(seed.advance() >> 18) as usize % 4])
                .collect::<Vec<_>>()
        };
        for k in [2, 3, 20, 60, 80, 100, 120] {
            let reference = [random(100), b"CG".repeat(90), random(200)].concat();
            let mut reads: Vec<_> = reference
                .windows(150)
                .step_by(7)
                .map(<[u8]>::to_vec)
                .collect();
            for (i, r) in reads.iter_mut().enumerate() {
                r[(i * 23) % 150] = b"NACGTR"[i % 6];
            }
            let (nodes, walk, ref_end) = index(&reference, &reads, k);
            let mut counts = FxHashMap::default();
            let mut wanted = Vec::new();
            for (id, r) in std::iter::once(&reference).chain(&reads).enumerate() {
                let mut end = None;
                for (pos, word) in valid_windows(r, k) {
                    if end != Some(pos) {
                        wanted.push(None);
                    }
                    end = Some(pos + 1);
                    let (n, reference_pos) = counts.entry(word).or_insert((0u32, Vec::new()));
                    if id == 0 {
                        reference_pos.push(pos);
                    } else {
                        *n += 1;
                    }
                    wanted.push(Some(word));
                }
                if id == 0 {
                    assert_eq!(ref_end, wanted.len());
                }
            }
            let expected: Vec<_> = counts
                .into_iter()
                .filter(|(_, (n, p))| *n >= 3 || !p.is_empty())
                .collect();
            assert_eq!(nodes.len(), expected.len());
            let mut ids = FxHashMap::default();
            for (i, (node, (word, (n, p)))) in nodes.iter().zip(expected).enumerate() {
                assert_eq!(
                    (node.word, node.depth, node.reference),
                    (word, n, (p.len() == 1).then(|| p[0]))
                );
                ids.insert(word, i);
            }
            let expected = wanted
                .into_iter()
                .map(|key| key.and_then(|s| ids.get(s).copied()).unwrap_or(BREAK))
                .collect::<Vec<_>>();
            assert_eq!(walk, expected);
        }
    }

    #[test]
    fn no_link_across_unknown_bases_low_depth_or_read_boundaries() {
        let mut reads = vec![b"ACGTNCCGA".to_vec(); 4];
        reads.push(b"GTCC".to_vec());
        let (mut nodes, walk, ref_end) = index(b"TAAC", &reads, 2);
        let (reference, reads) = walk.split_at(ref_end);
        connect(&mut nodes, reads, 1);
        connect(&mut nodes, reference, 0);
        let edges = |from: &[u8]| {
            nodes
                .iter()
                .find(|n| n.word == from)
                .unwrap()
                .outgoing
                .iter()
                .map(|&(i, count)| (nodes[i].word, count))
                .collect::<Vec<_>>()
        };
        assert!(edges(b"GT").is_empty());
        assert!(edges(b"GA").is_empty());
        assert_eq!(edges(b"AC"), [(b"CG".as_slice(), 4)]);
        assert_eq!(edges(b"AA"), [(b"AC".as_slice(), 0)]);
        assert!(!nodes.iter().any(|n| n.word == b"TC"));
    }

    #[test]
    fn adjacent_edges_do_not_prove_a_short_three_unit_path() {
        let mut graph = Graph {
            units: vec![],
            k: 60,
            links: FxHashMap::default(),
        };
        graph.units.extend((0..3).map(|_| Unit {
            bases: vec![b'A'; 62],
            anchor: None,
            head: 4.,
            tail: 4.,
            edges: vec![],
        }));
        graph.links.insert(vec![1, 2], 4);
        graph.links.insert(vec![0, 1], 5);
        assert!(graph.supports_suffix(&[0, 1]));
        assert!(!graph.supports_suffix(&[0, 1, 2]));
        graph.links.insert(vec![0, 1, 2], 2);
        assert!(!graph.supports_suffix(&[0, 1, 2]));
        graph.links.insert(vec![0, 1, 2], 3);
        assert!(graph.supports_suffix(&[0, 1, 2]));
        graph.links.remove(&vec![0, 1, 2]);
        graph.units[1].bases.resize(109, b'A');
        assert!(graph.supports_suffix(&[0, 1, 2]));
    }

    #[test]
    fn key_unitigs_require_mean_depth_and_never_anchor_a_cycle() {
        fn line(n: usize, total: u32, circle: bool) -> Graph {
            let nodes: Vec<_> = (0..n)
                .map(|i| Node {
                    word: b"AAA",
                    depth: if i == 0 { total } else { 0 },
                    reference: Some(i),
                    incoming: usize::from(i > 0 || circle),
                    outgoing: if i + 1 < n || circle {
                        vec![((i + 1) % n, 3)]
                    } else {
                        vec![]
                    },
                })
                .collect();
            compact(&nodes, 3).0
        }
        assert_eq!(line(29, 40, false).units[0].anchor, None);
        assert_eq!(line(30, 29, false).units[0].anchor, None);
        assert_eq!(line(30, 30, false).units[0].anchor, Some(0));
        let repeat = line(30, 90, true);
        assert_eq!(repeat.units[0].anchor, None);
        assert_eq!(repeat.units[0].edges, [(0, 3)]);
    }
}
