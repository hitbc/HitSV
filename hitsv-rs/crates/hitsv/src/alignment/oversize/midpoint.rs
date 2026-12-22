//! Linear-space global split for a long interval with unreliable seeds.
//! Sweep from both ends to the middle row. At a column on that row an
//! optimum either separates into two ordinary paths, or crosses the row
//! inside one vertical gap. For a crossing, join the two arms of the
//! SAME affine piece and refund one opening penalty. Return both ends
//! of the gap so every child can start a normal, independent Extd2 call.
use anyhow::{Context, Result, ensure};
use sw_lib::{NT4, Scoring};

const NEG: i32 = i32::MIN / 3;

#[derive(Clone, Copy)]
struct Arm {
    score: i32,
    len: u32,
}

impl Arm {
    const EMPTY: Self = Self { score: NEG, len: 0 };

    #[inline]
    fn advance(&mut self, top: i32, open: i32, extend: i32) {
        let start = top - open;
        self.len = if self.score > start { self.len + 1 } else { 1 };
        self.score = self.score.max(start) - extend;
    }
}

#[derive(Clone, Copy)]
struct Cell {
    best: i32,
    short: Arm,
    long: Arm,
}

impl Cell {
    const OUTSIDE: Self = Self {
        best: NEG,
        short: Arm::EMPTY,
        long: Arm::EMPTY,
    };
}

/// Allowed range of row minus column is -extra ..= delta + extra.
/// Reversing both axes maps this interval onto itself.
#[derive(Clone, Copy)]
struct Corridor {
    delta: usize,
    extra: usize,
}

/// A narrow exploratory sweep supplies a feasible score, never a cut.
/// With n >= m, any path travelling x diagonals beyond [0, n-m] can
/// pair at most m-x bases and must pay for at least n-m+2x gap bases.
/// Ignoring opens and assuming only matches and the cheaper extension
/// gives an upper bound. Keep *all* diagonals that can tie the probe.
fn corridor(rows: &[u8], cols: &[u8], scoring: Scoring) -> Result<Corridor> {
    let m = cols.len();
    let delta = rows.len() - m;
    let trial = Corridor { delta, extra: 128 };
    // When the required drift itself is wide a probe would need most
    // of the matrix. Use the original unpruned calculation directly.
    if delta + 2 * trial.extra >= m / 4 {
        return Ok(Corridor { delta, extra: m });
    }
    let bound = sweep::<false>(rows, cols, scoring, trial)?[m].best;
    let [a, _, _, e, _, e2] = scoring.parameters();
    let gap = e.min(e2);
    let slack = a * m as i32 - gap * delta as i32 - bound;
    ensure!(slack >= 0, "invalid exploratory scaffold score");
    let extra = (slack / (a + 2 * gap)) as usize;
    Ok(Corridor {
        delta,
        extra: extra.min(m),
    })
}

/// A split between prefixes and suffixes in the caller's original axes.
/// If either right coordinate exceeds its left one, emit that entire gap.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Split {
    pub left: (usize, usize),
    pub right: (usize, usize),
    pub score: i32,
}

/// Last DP row, including leading gaps. Coordinates run away from the
/// corresponding end. The inner loop stores only the two vertical states
/// and the best score. Both horizontal states stay in registers.
fn sweep<const REVERSE: bool>(
    rows: &[u8],
    cols: &[u8],
    scoring: Scoring,
    band: Corridor,
) -> Result<Vec<Cell>> {
    let [reward, mismatch, open, ext, open2, ext2] = scoring.parameters();
    let mut row = Vec::new();
    row.try_reserve_exact(cols.len() + 1)
        .context("allocate scaffold scores")?;
    row.extend((0..=cols.len()).map(|j| Cell {
        best: if j <= band.extra {
            -scoring.gap(j)
        } else {
            NEG
        },
        short: Arm::EMPTY,
        long: Arm::EMPTY,
    }));
    let mut symbols = Vec::new();
    symbols
        .try_reserve_exact(cols.len())
        .context("encode scaffold columns")?;
    symbols.extend(cols.iter().map(|&c| NT4[c as usize]));
    if REVERSE {
        symbols.reverse();
    }
    // Each sweep uses one fixed scoring scheme. NT4 encodes ambiguity
    // as 4. Penalize even N/N by E2, independently of EQX presentation.
    let mut table = [[-mismatch; 5]; 5];
    for (x, row) in table.iter_mut().enumerate() {
        row[x] = reward;
        row[4] = -ext2;
    }
    table[4].fill(-ext2);
    for i in 0..rows.len() {
        let base = rows[if REVERSE { rows.len() - 1 - i } else { i }];
        let x = NT4[base as usize];
        let values = &table[x as usize];
        let index = i + 1;
        let start = index.saturating_sub(band.delta + band.extra);
        let end = (index + band.extra).min(cols.len());
        let lo = start.max(1);
        let edge = &mut row[lo - 1];
        let mut diag = edge.best;
        // Both bounds advance by at most one. Clear the one obsolete
        // column after saving its diagonal. New columns start unreachable.
        if start == 0 {
            edge.short.advance(diag, open, ext);
            edge.long.advance(diag, open2, ext2);
            edge.best = edge.short.score.max(edge.long.score);
        } else {
            *edge = Cell::OUTSIDE;
        }
        let mut left = edge.best;
        let (mut h, mut h2) = (NEG, NEG);
        for (cell, &y) in row[lo..=end].iter_mut().zip(&symbols[lo - 1..end]) {
            let top = cell.best;
            cell.short.advance(top, open, ext);
            cell.long.advance(top, open2, ext2);
            // Subtract extension on both alternatives before taking
            // the maximum. This shortens the dependency on the previous
            // column without changing scores or vertical gap tie breaks.
            h = (h - ext).max(left - (open + ext));
            h2 = (h2 - ext2).max(left - (open2 + ext2));
            let sub = values[y as usize];
            let vertical = cell.short.score.max(cell.long.score);
            left = (diag + sub).max(vertical).max(h.max(h2));
            cell.best = left;
            diag = top;
        }
    }
    Ok(row)
}

/// Locate a split on an optimal global path for an unseeded interval.
/// Return the entire crossing gap if the optimal split lands inside it.
/// Reserve the two rows and reversed codes before any child alignment.
pub(super) fn find(query: &[u8], target: &[u8], scoring: Scoring, budget: usize) -> Result<Split> {
    // Bisect the longer axis. The space bound includes two score rows
    // and the NT4 columns used during the reverse pass. All three drop
    // before either child allocates its traceback.
    let swap = query.len() < target.len();
    let (rows, cols) = if swap {
        (target, query)
    } else {
        (query, target)
    };
    let (n, m) = (rows.len(), cols.len());
    let cost = 2 * size_of::<Cell>() + 1;
    let bytes = (m + 1)
        .checked_mul(cost)
        .context("scaffold score size overflow")?;
    ensure!(
        bytes <= budget,
        "scaffold split for {n} x {m} bp needs {bytes} bytes, budget is {budget}"
    );
    let [a, b, o, e, o2, e2] = scoring.parameters();
    // Bound every possible score and the sum of forward and reverse
    // scores. HitSV presets fit easily, even on multi-megabase input.
    let worst = a.max(b).max(o + e).max(o2 + e2) as usize;
    ensure!(
        n >= 2 && m > 0 && n <= (i32::MAX as usize / 4) / worst,
        "invalid dimensions for scaffold split {n} x {m}"
    );
    let mid = n / 2;
    let band = corridor(rows, cols, scoring)?;
    let forward = sweep::<false>(&rows[..mid], cols, scoring, band)?;
    let reverse = sweep::<true>(&rows[mid..], cols, scoring, band)?;
    let mut split = Split {
        left: (0, 0),
        right: (0, 0),
        score: NEG,
    };
    // On ties, prefer a split close to the diagonal from the far end.
    // This puts otherwise interchangeable gaps towards the left.
    let mut distance = usize::MAX;
    for (j, (f, r)) in forward.iter().zip(reverse.iter().rev()).enumerate() {
        if f.best == NEG || r.best == NEG {
            continue;
        }
        let offset = (m - j).abs_diff(n - mid);
        let mut consider = |score, before, after| {
            if score > split.score || (score == split.score && offset < distance) {
                split = Split {
                    left: (mid - before, j),
                    right: (mid + after, j),
                    score,
                };
                distance = offset;
            }
        };
        consider(f.best + r.best, 0, 0);
        for (front, back, open) in [(f.short, r.short, o), (f.long, r.long, o2)] {
            consider(
                front.score + back.score + open,
                front.len as usize,
                back.len as usize,
            );
        }
    }
    if swap {
        split.left = (split.left.1, split.left.0);
        split.right = (split.right.1, split.right.0);
    }
    Ok(split)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        alignment::{Aligner, DEFAULT_BUDGET, Preset},
        dna::Generator,
    };

    #[test]
    fn both_sweeps_score_every_symbol_pair_like_extd2() -> Result<()> {
        let mut aligner = Aligner::new(DEFAULT_BUDGET)?;
        let band = Corridor { delta: 0, extra: 1 };
        for preset in [
            Preset::Asm5,
            Preset::Asm10,
            Preset::Asm20,
            Preset::M2,
            Preset::Joint,
            Preset::Genotype,
        ] {
            let s = preset.scoring();
            for &x in b"ACGTNRa" {
                for &y in b"ACGTNYt" {
                    let score = aligner.align(&[x], &[y], s, 1, u16::MAX)?.score;
                    assert_eq!(sweep::<false>(&[x], &[y], s, band)?[1].best, score);
                    assert_eq!(sweep::<true>(&[x], &[y], s, band)?[1].best, score);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn bounds_include_exact_optima_even_outside_the_probe() -> Result<()> {
        let mut rng = Generator(890);
        let mut seq = |n| {
            (0..n)
                .map(|_| b"ACGT"[(rng.advance() >> 17) as usize % 4])
                .collect::<Vec<_>>()
        };
        let target = seq(1650);
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        let s = Preset::Asm10.scoring();
        let perfect = corridor(&target, &target, s)?;
        assert_eq!(perfect.extra, 0);
        let cut = find(&target, &target, s, DEFAULT_BUDGET)?;
        assert_eq!(cut.left, (825, 825));
        assert_eq!(cut.score, 1650);
        // The most economical alignment has a 200-base displacement,
        // outside the trial's 128 diagonals. A narrow probe must expand.
        let moved = [
            &target[..210],
            &seq(200),
            &target[210..1250],
            &target[1450..],
        ]
        .concat();
        let mut noisy = target.clone();
        noisy.splice(700..700, seq(60));
        noisy[720..800].fill(b'N');
        let unrelated = seq(1650);
        assert!(corridor(&moved, &target, s)?.extra >= 200);
        for (q, preset) in [
            (&moved, Preset::Asm10),
            (&noisy, Preset::Asm5),
            (&unrelated, Preset::Genotype),
            (&target, Preset::M2),
        ] {
            let s = preset.scoring();
            let expected = a.align(q, &target, s, q.len(), u16::MAX)?;
            for (x, y) in [(q, &target), (&target, q)] {
                let cut = find(x, y, s, DEFAULT_BUDGET)?;
                assert_eq!(cut.score, expected.score);
            }
        }
        Ok(())
    }
}
