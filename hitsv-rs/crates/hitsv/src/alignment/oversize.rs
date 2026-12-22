//! Keep the existing scaffold routing independent of sw_lib's memory plan.
//! Never truncate a scaffold or use a budget failure as a split trigger.
mod midpoint;
use super::{Aligner, Op, Path, Preset, SCAFFOLD_AXIS};
use crate::dna::words;
use anyhow::{Context, Result, ensure};
use sw_lib::StopReason;
use rustc_hash::FxHashMap;

const K: usize = 31;

impl Aligner {
    /// Preserve the legacy padded retry when it fits. For larger inputs,
    /// use an unpadded path, then split only when an axis exceeds the HitSV
    /// threshold. This preserves how a crossing gap is scored.
    pub fn contig_path(&mut self, q: &[u8], t: &[u8], preset: Preset) -> Result<Path> {
        ensure!(!q.is_empty() && !t.is_empty(), "empty contig or target");
        let n = q.len().max(t.len());
        if n.saturating_add(2 * super::padding(q.len(), t.len())) <= SCAFFOLD_AXIS {
            match self.realign(q, t, preset) {
                Ok(a) => return Ok(a.path),
                // Errors reported by the library (including trace budget)
                // are fatal. A path crossing a synthetic flank is retried
                // on the original sequence instead of clipping into it.
                Err(e) if e.is::<sw_lib::Error>() => return Err(e),
                Err(e) => tracing::debug!(%e,"retry alignment without synthetic flanks"),
            }
        }
        tracing::debug!(
            query = q.len(),
            target = t.len(),
            "using unpadded contig alignment"
        );
        let mut path = Path::default();
        if n <= SCAFFOLD_AXIS {
            self.append_piece(&mut path, q, t, preset)?;
        } else {
            let mut prev = (0, 0);
            let anchors = chain(q, t);
            if !usable_chain(q, t, &anchors) {
                let score = self.unseeded(&mut path, q, t, preset, SCAFFOLD_AXIS)?;
                ensure!(
                    path.consumed() == (q.len(), t.len()),
                    "linear-space scaffold traceback consumption mismatch"
                );
                tracing::info!(
                    query = q.len(),
                    target = t.len(),
                    anchors = anchors.len(),
                    score,
                    "realigned long scaffold by linear-space split"
                );
                return Ok(path);
            }
            tracing::debug!(
                anchors = anchors.len(),
                "split scaffold at collinear exact anchors"
            );
            for (i, j) in anchors {
                self.append_piece(&mut path, &q[prev.0..i], &t[prev.1..j], preset)?;
                path.push(Op::Match, K);
                prev = (i + K, j + K);
            }
            self.append_piece(&mut path, &q[prev.0..], &t[prev.1..], preset)?;
        }
        ensure!(
            path.consumed() == (q.len(), t.len()),
            "scaffold traceback consumption mismatch"
        );
        Ok(path)
    }

    /// Use Extd2 on both sides of an exact global split. Rows only
    /// locate a cut, never produce a partial CIGAR. Check the reconstructed
    /// score before publishing any result, including across a spanning gap.
    fn unseeded(
        &mut self,
        path: &mut Path,
        q: &[u8],
        t: &[u8],
        preset: Preset,
        limit: usize,
    ) -> Result<i32> {
        let s = preset.scoring();
        let extent = q.len().max(t.len());
        if q.is_empty() || t.is_empty() {
            path.push(if q.is_empty() { Op::Del } else { Op::Ins }, extent);
            return Ok(-s.gap(extent));
        }
        if extent <= limit {
            self.prepare(q, t, 0)?;
            // Both endpoints are fixed. Neither a finite band nor a finite
            // Z-drop (even u16::MAX) is appropriate for an exact child.
            let opts = super::extd2_options(s, None, None, sw_lib::Output::Eqx);
            let a = self.eqx_options(opts)?;
            ensure!(
                a.stop == StopReason::Completed && a.path.consumed() == (q.len(), t.len()),
                "incomplete Extd2 child of a scaffold split"
            );
            for run in a.path.0 {
                path.push(run.op, run.len);
            }
            return Ok(a.score);
        }
        let cut = midpoint::find(q, t, s, self.budget)?;
        let ((x, y), (u, v)) = (cut.left, cut.right);
        let score = self.unseeded(path, &q[..x], &t[..y], preset, limit)?;
        path.push(Op::Ins, u - x);
        path.push(Op::Del, v - y);
        let tail = self.unseeded(path, &q[u..], &t[v..], preset, limit)?;
        ensure!(
            score + tail - s.gap(u - x) - s.gap(v - y) == cut.score,
            "scaffold split changed the global alignment score"
        );
        Ok(cut.score)
    }

    fn append_piece(&mut self, path: &mut Path, q: &[u8], t: &[u8], preset: Preset) -> Result<()> {
        let (prefix, suffix) = common_edges(q, t);
        path.push(Op::Match, prefix);
        let (q, t) = (&q[prefix..q.len() - suffix], &t[prefix..t.len() - suffix]);
        // Seeded pieces also have fixed endpoints. The same routine handles
        // pure insertions and deletions without allocating a score matrix.
        self.unseeded(path, q, t, preset, SCAFFOLD_AXIS)
            .context("fixed-end Extd2 between scaffold anchors")?;
        path.push(Op::Match, suffix);
        Ok(())
    }
}

/// A seed outside the C long-window band, or an unresolved piece
/// beyond the scaffold threshold, is weak evidence for committing a split.
/// Reconsider the whole interval in that case. A pure insertion/deletion
/// after trimming its exact ends needs no score matrix.
fn usable_chain(q: &[u8], t: &[u8], seeds: &[(usize, usize)]) -> bool {
    let band = 30_000.max(q.len().abs_diff(t.len()));
    let (mut x, mut y) = (0, 0);
    for (i, j) in seeds.iter().copied().chain([(q.len(), t.len())]) {
        if i.abs_diff(j) > band {
            return false;
        }
        if (i - x).max(j - y) > SCAFFOLD_AXIS {
            let (a, b) = (&q[x..i], &t[y..j]);
            let (left, right) = common_edges(a, b);
            let skip = left + right;
            if a.len().min(b.len()) > skip && a.len().max(b.len()) - skip > SCAFFOLD_AXIS {
                return false;
            }
        }
        (x, y) = (i + K, j + K);
    }
    true
}

fn common_edges(q: &[u8], t: &[u8]) -> (usize, usize) {
    let left = q.iter().zip(t).take_while(|(a, b)| a == b).count();
    let right = q[left..]
        .iter()
        .rev()
        .zip(t[left..].iter().rev())
        .take_while(|(a, b)| a == b)
        .count();
    (left, right)
}

/// Sample query seeds for memory efficiency, retaining only those occurring
/// once on both sequences. Recover a longest strictly increasing target chain.
fn chain(q: &[u8], t: &[u8]) -> Vec<(usize, usize)> {
    let mut index = FxHashMap::default();
    for (pos, key) in words(q, K).filter(|(i, _)| i % K == 0) {
        index
            .entry(key)
            .and_modify(|x: &mut (usize, Option<usize>)| x.0 = usize::MAX)
            .or_insert((pos, None));
    }
    for (i, k) in words(q, K) {
        if let Some(v) = index.get_mut(&k)
            && v.0 != i
        {
            v.0 = usize::MAX;
        }
    }
    for (i, k) in words(t, K) {
        if let Some(v) = index.get_mut(&k) {
            if v.1.is_some() {
                v.0 = usize::MAX;
            }
            v.1 = Some(i);
        }
    }
    let mut points: Vec<_> = index
        .into_values()
        .filter_map(|(i, j)| (i != usize::MAX).then_some((i, j?)))
        .collect();
    points.sort_unstable();
    let mut tails: Vec<usize> = vec![];
    let mut prev = Vec::with_capacity(points.len());
    for (id, &(_, j)) in points.iter().enumerate() {
        let rank = tails.partition_point(|&v| points[v].1 < j);
        prev.push(rank.checked_sub(1).map(|i| tails[i]));
        if rank == tails.len() {
            tails.push(id)
        } else {
            tails[rank] = id
        }
    }
    let mut pos = tails.last().copied();
    let mut seeds = Vec::new();
    let mut last = t.len();
    while let Some(i) = pos {
        if points[i].1 + K <= last {
            seeds.push(points[i]);
            last = points[i].1;
        }
        pos = prev[i];
    }
    seeds.reverse();
    seeds
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{alignment::DEFAULT_BUDGET, dna::Generator};

    fn replay(q: &[u8], t: &[u8], path: &Path, preset: Preset) -> i32 {
        use sw_lib::NT4;
        let s = preset.scoring();
        let [reward, mismatch, _, _, _, ambiguous] = s.parameters();
        let (mut x, mut y, mut score) = (0, 0, 0);
        for r in &path.0 {
            if r.paired() {
                for j in 0..r.len {
                    let (a, b) = (NT4[q[x + j] as usize], NT4[t[y + j] as usize]);
                    assert_eq!(a == b, r.op == Op::Match);
                    score += if a == 4 || b == 4 {
                        -ambiguous
                    } else if a == b {
                        reward
                    } else {
                        -mismatch
                    };
                }
            } else {
                score -= s.gap(r.len);
            }
            x += r.query();
            y += r.target();
        }
        assert_eq!((x, y), (q.len(), t.len()));
        score
    }

    #[test]
    fn divided_trace_matches_unsplit_global_scores_and_replays() -> Result<()> {
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        let mut rng = Generator(990);
        let mut seq = |len| {
            (0..len)
                .map(|_| b"ACGTN"[rng.advance() as usize % 5])
                .collect::<Vec<_>>()
        };
        for preset in [
            Preset::Asm5,
            Preset::Asm10,
            Preset::Asm20,
            Preset::M2,
            Preset::Genotype,
            Preset::Joint,
        ] {
            for i in 0..100 {
                let q = seq((31 * i) % 109 + 1);
                let t = seq((49 * i) % 107 + 1);
                let direct = a.align(&q, &t, preset.scoring(), 110, u16::MAX)?;
                let mut path = Path::default();
                let score = a.unseeded(&mut path, &q, &t, preset, 11)?;
                assert_eq!(score, direct.score, "{preset:?} pair {i}");
                assert_eq!(score, replay(&q, &t, &path, preset));
            }
        }
        Ok(())
    }

    #[test]
    fn spanning_gap_is_not_charged_twice_or_truncated() -> Result<()> {
        let t = b"ACGTACCGTGTGATCCCTGTGTACATAGACTGCATGCAGTGTTTACAATTTACACACAGT";
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        let preset = Preset::Asm10;
        for n in [4, 24, 68, 50_009, 132_316] {
            let query = [&t[..30], &vec![b'N'; n], &t[30..]].concat();
            for (q, t, op) in [(&query[..], &t[..], Op::Ins), (&t[..], &query[..], Op::Del)] {
                let mut path = Path::default();
                let score = a.unseeded(&mut path, q, t, preset, 55)?;
                assert_eq!(score, t.len().min(q.len()) as i32 - preset.scoring().gap(n));
                assert_eq!(score, replay(q, t, &path, preset));
                assert!(path.0.iter().any(|r| r.op == op && r.len == n));
            }
        }
        Ok(())
    }

    #[test]
    fn avoid_out_of_band_seed_and_honor_workspace_limit() {
        let seq = vec![b'A'; 68_000];
        assert!(!usable_chain(&seq, &seq, &[(10_000, 42_000)]));
        assert!(!usable_chain(&seq, &vec![b'C'; 67_000], &[(22, 1)]));
        assert!(midpoint::find(&seq, &seq, Preset::Asm10.scoring(), 1024).is_err());
    }

    #[test]
    fn long_scaffold_consumes_both_axes_with_large_indel() -> Result<()> {
        let mut rng = Generator(567);
        let refseq: Vec<_> = (0..65_000)
            .map(|_| b"ACGT"[(rng.advance() & 3) as usize])
            .collect();
        let mut alt = refseq.clone();
        alt.splice(14000..14000, std::iter::repeat_n(b'A', 60_000));
        alt[500] = if alt[500] == b'A' { b'T' } else { b'A' };
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        for (q, t, op) in [(&alt, &refseq, Op::Ins), (&refseq, &alt, Op::Del)] {
            let path = a.contig_path(q, t, Preset::Asm5)?;
            assert_eq!(path.consumed(), (q.len(), t.len()));
            assert!(path.0.iter().any(|r| r.op == op && r.len == 60_000));
            assert!(path.0.iter().any(|r| r.op == Op::Diff && r.len == 1));
        }
        Ok(())
    }
}
