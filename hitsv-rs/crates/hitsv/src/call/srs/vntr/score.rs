//! Diploid depth fit following KeyNodePath::calFitRateM2. Account for
//! multiple visits to the same unitig before comparing its end depths.
use super::graph::Graph;
use rustc_hash::{FxHashMap, FxHashSet};

pub struct Route {
    pub path: Vec<usize>,
    pub delta: i64,
}
pub struct Fit {
    pub indices: [usize; 2],
    pub qual: i32,
    pub homozygous: bool,
}

fn cost(g: &Graph, a: &Route, b: &Route, missing: u64) -> f64 {
    let mut counts = FxHashMap::<usize, usize>::default();
    for &u in a.path.iter().chain(&b.path) {
        *counts.entry(u).or_default() += 1;
    }
    let mut used = FxHashSet::default();
    let mut error = 0.;
    for edge in a.path.windows(2).chain(b.path.windows(2)) {
        let (u, v) = (edge[0], edge[1]);
        if !used.insert((u, v)) {
            continue;
        }
        let l = g.units[u].tail * counts[&v] as f64;
        let r = g.units[v].head * counts[&u] as f64;
        error += (l - r).abs() / 60.;
    }
    let mut score = error / used.len().max(1) as f64;
    if a.delta.abs_diff(b.delta) < 5 {
        score *= 0.7;
    } else if a.delta.abs() < 5 && b.delta.abs() < 5 {
        score *= 0.6;
    } else if a.delta.abs() < 5 || b.delta.abs() < 5 {
        score *= 0.85;
    }
    if used.len() > 25 || (used.len() > 15 && a.path == b.path) {
        score *= 4.;
    }
    score + 0.03 * missing as f64
}
fn equivalent(x: i64, y: i64) -> bool {
    x.abs_diff(y) <= 10 || x.abs_diff(y) * 5 <= y.unsigned_abs()
}

/// Compare pairs of paths using observed link depths. Count a link
/// only once when explaining its coverage, even if both haplotypes
/// traverse it. Exclude dead ends from the unused-link penalty.
pub fn choose(g: &Graph, paths: &[Route], min: usize) -> Option<Fit> {
    // Count unused links only across viable candidate paths (not dead ends).
    let mut lookup = FxHashMap::default();
    let mut depths = vec![];
    let mut links = vec![];
    for path in paths {
        let mut ids = vec![];
        for (link, depth) in g.observed_links(&path.path) {
            let id = *lookup.entry(link).or_insert_with(|| {
                depths.push(depth as u64);
                depths.len() - 1
            });
            ids.push(id);
        }
        ids.sort_unstable();
        ids.dedup();
        links.push(ids);
    }
    let total = depths.iter().sum::<u64>();
    let mut used = vec![false; depths.len()];
    let mut pairs = vec![];
    for (i, a) in paths.iter().enumerate() {
        let mut unused = total;
        for &id in &links[i] {
            used[id] = true;
            unused -= depths[id];
        }
        for (j, b) in paths.iter().enumerate().skip(i) {
            let missing = unused
                - links[j]
                    .iter()
                    .filter(|&&id| !used[id])
                    .map(|&id| depths[id])
                    .sum::<u64>();
            let mut sizes = [a.delta.abs(), b.delta.abs()];
            sizes.sort_unstable();
            pairs.push((cost(g, a, b, missing), [i, j], sizes));
        }
        for &id in &links[i] {
            used[id] = false;
        }
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let &(score, [a, b], [s, t]) = pairs.first()?;
    let max = match pairs.len() {
        1 => 0.60,
        2..=3 => 0.4,
        _ => 0.3,
    };
    if score > max || t < min as i64 {
        return None;
    }
    let mut qual = 30;
    if pairs.len() > 3
        && let Some(&(second, _, _)) = pairs
            .iter()
            .skip(1)
            .find(|&&(_, _, [u, v])| !equivalent(s, u) || !equivalent(t, v))
    {
        let ratio = second / score.max(1e-6);
        qual = if ratio < 1.1 {
            return None;
        } else if ratio < 1.2 {
            3
        } else if ratio < 1.5 {
            10
        } else if ratio < 2. {
            15
        } else {
            30
        };
    }
    let homozygous = paths[a].delta.abs_diff(paths[b].delta) < 5
        || (s * 10 > t * 9 && paths[a].delta.signum() == paths[b].delta.signum());
    Some(Fit {
        indices: [a, b],
        qual,
        homozygous,
    })
}
