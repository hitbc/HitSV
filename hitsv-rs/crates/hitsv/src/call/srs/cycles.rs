//! Cycle membership shared by the greedy and VNTR de Bruijn graphs.
//! Both traversals preserve the caller's edge order without building
//! another copy of the graph or recursing through long linear chains.

/// Iterative Tarjan traversal. Mark every member of a nontrivial strongly
/// connected component up to the chosen size. Self-loops are always
/// repetitive, even in a larger component. Discovery numbers start at 1.
pub(super) fn members<I: Iterator<Item = usize>>(
    n: usize,
    max_size: usize,
    neighbors: impl Fn(usize) -> I,
) -> Vec<bool> {
    let mut repeated = vec![false; n];
    let mut pending = vec![false; n];
    let mut index = vec![0usize; n];
    let mut low = vec![0usize; n];
    let mut count = 0;
    let mut stack = Vec::new();
    let mut walk = Vec::<(usize, I)>::new();
    for root in 0..n {
        if index[root] != 0 {
            continue;
        }
        walk.push((root, neighbors(root)));
        while let Some((id, edges)) = walk.last_mut() {
            let u = *id;
            if index[u] == 0 {
                count += 1;
                index[u] = count;
                low[u] = count;
                pending[u] = true;
                stack.push(u);
            }
            if let Some(v) = edges.next() {
                if v == u {
                    repeated[u] = true;
                }
                if index[v] == 0 {
                    walk.push((v, neighbors(v)));
                } else if pending[v] {
                    low[u] = low[u].min(index[v]);
                }
                continue;
            }
            walk.pop();
            if let Some(&(v, _)) = walk.last() {
                low[v] = low[v].min(low[u]);
            }
            if low[u] == index[u] {
                let first = stack
                    .iter()
                    .rposition(|&v| v == u)
                    .expect("open component root");
                let cyclic = (2..=max_size).contains(&(stack.len() - first));
                for v in stack.drain(first..) {
                    repeated[v] |= cyclic;
                    pending[v] = false;
                }
            }
        }
    }
    repeated
}

#[cfg(test)]
mod tests {
    use super::members;

    #[test]
    fn graph_specific_thresholds_and_self_loops_are_independent() {
        let mut edges = vec![Vec::new(); 56];
        for (u, row) in edges.iter_mut().take(52).enumerate() {
            row.push((u + 1) % 52);
        }
        edges[0].push(0);
        edges[3].push(52);
        edges[52].push(53);
        edges[53].extend([54, 55]);
        edges[54].push(53);
        let walk = |u: usize| edges[u].iter().copied();
        let greedy = members(edges.len(), 51, walk);
        let vntr = members(edges.len(), edges.len(), walk);
        for i in 0..edges.len() {
            assert_eq!(greedy[i], matches!(i, 0 | 53 | 54));
            assert_eq!(vntr[i], i != 52 && i != 55);
        }
    }

    #[test]
    fn long_acyclic_prefix_does_not_use_the_call_stack() {
        let n = 65536;
        let mask = members(n, n, |i| std::iter::once((i + 1).min(n - 1)));
        assert!(mask[n - 1] && !mask[..n - 1].contains(&true));
    }
}
