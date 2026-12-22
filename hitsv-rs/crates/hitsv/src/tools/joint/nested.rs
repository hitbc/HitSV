//! Nested insertion diagnostics in three coordinate systems.
use super::{Analysis, Cigar, Comparison, Contig, Event, Op};
use anyhow::Result;
use std::io::Write;

/// The first column at the breakpoint is the center, including any
/// insertion at that coordinate. Flipping exchanges which gaps advance
/// the coordinate. A gap counts once, a substitution once per base.
///
/// The CIGAR is coalesced by Path::push. A run of more than 50 matches
/// on either side delimits the window. A run containing the center can
/// supply both anchors. Work per run keeps the scratch space constant.
fn mismatch(path: &Cigar, point: usize, flip: bool) -> Option<(bool, String)> {
    const FLANK: usize = 50;
    let (mut left, mut right) = (0, 0);
    let (mut total, mut errors) = (0, 0);
    let (mut pos, mut found) = (0, false);
    for &run in &path.0 {
        let step = if flip { run.query() } else { run.target() };
        // An insertion has one observable coordinate even at the end.
        let hit = !found && (pos..pos + step.max(1)).contains(&point);
        if run.op == Op::Match {
            let end = pos + step;
            if found && step > FLANK {
                break;
            }
            let before = if hit { point - pos } else { step };
            if !found && before > FLANK {
                left = pos + before;
                total = 0;
                errors = 0;
            }
            if hit && end - point - 1 > FLANK {
                found = true;
                right = point;
                total += point + 1 - left.max(pos);
                break;
            }
            total += end - left.max(pos);
        } else {
            let n = if run.op == Op::Diff { run.len } else { 1 };
            errors += n;
            total += n;
        }
        found |= hit;
        right = pos + step.saturating_sub(1);
        pos += step;
    }
    if !found {
        return None;
    }
    let rate = errors as f64 / total as f64;
    Some((
        right - left > 100 && rate > 0.1,
        format!("{left};{right};{rate:.6}"),
    ))
}

impl Contig {
    fn region_index(&self, point: usize) -> (bool, i32) {
        let is_repeat = self.repeated.get(point).copied().unwrap_or(false);
        let id = self
            .regions
            .iter()
            .filter(|r| self.repeated[r.start] == is_repeat)
            .position(|r| r.contains(&point));
        (is_repeat, id.map_or(-1, |n| n as i32))
    }
}

impl Event {
    fn replacement(&self, events: &[Self], idx: usize) -> (i32, f32) {
        let a = &self.gap;
        let adjacent = idx.checked_sub(1).into_iter().chain([idx + 1]);
        adjacent
            .filter_map(|i| events.get(i))
            .map(|e| &e.gap)
            .filter(|b| b.insertion != a.insertion)
            .map(|b| {
                let dist =
                    a.bp.abs_diff(b.seq.start)
                        .min(a.bp.abs_diff(b.seq.end))
                        .min(b.bp.abs_diff(a.seq.start))
                        .min(b.bp.abs_diff(a.seq.end));
                let d =
                    a.seq.len().abs_diff(b.seq.len()) as f32 / a.seq.len().min(b.seq.len()) as f32;
                (dist as i32, d)
            })
            .min_by_key(|x| x.0)
            .unwrap_or((-1, -1.0))
    }
}

impl Analysis {
    fn nest_fields(&self, e: &Event, cmp: &Comparison, anchor: usize) -> Option<String> {
        let g = &e.gap;
        let (a, ab) = mismatch(&cmp.path, g.bp, !g.insertion)?;
        let (b, br) = mismatch(self.contigs[g.base].path(), e.pos, false)?;
        let (c, ar) = mismatch(self.contigs[g.inserted].path(), anchor, false)?;
        Some(format!(
            "is_many_mismatch;{};{a};{b};{c};result_3_2;{ab};result_2_ref;{br};result_3_ref;{ar}",
            a || b || c
        ))
    }

    /// For each nested event, relate the sample-to-sample gap to the two
    /// sample-to-reference paths. When either projection is missing, omit
    /// the mismatch estimate but retain the structural fields.
    pub(super) fn nested(&self, out: &mut dyn Write) -> Result<()> {
        writeln!(out, "nestedStructures_detail")?;
        let reference = &self.contigs[0];
        let mut pairs = self
            .comparisons
            .iter()
            .filter(|c| c.events.iter().any(|e| e.nested.is_some()))
            .map(|c| (format!("CON_{}_{}", c.query, c.target_group), c))
            .collect::<Vec<_>>();
        pairs.sort_by(|a, b| a.0.cmp(&b.0));
        for (key, cmp) in pairs {
            for (idx, e) in cmp.events.iter().enumerate() {
                let Some(len) = e.nested else {
                    continue;
                };
                let g = &e.gap;
                let b = &self.contigs[g.base];
                let a = &self.contigs[g.inserted];
                let (r_rep, r_id) = reference.region_index(e.pos);
                let (b_rep, b_id) = b.region_index(g.bp);
                let alt = self.to_ref[g.inserted]
                    .iter()
                    .rev()
                    .find(|v| v.insertion && v.seq.start <= g.seq.end && v.seq.end >= g.seq.start)
                    .map(|v| v.bp);
                let detail = alt
                    .filter(|&n| n > 0)
                    .and_then(|n| self.nest_fields(e, cmp, n))
                    .unwrap_or_else(|| "NA".to_owned());
                let mei = g
                    .seq
                    .clone()
                    .filter(|i| a.rm.iter().any(|r| r.mobile() && r.interval.contains(i)))
                    .count();
                let (dist, ratio) = e.replacement(&cmp.events, idx);
                let other = g.seq.len() - e.repeat_len;
                let rate = other as f32 / g.seq.len() as f32;
                write!(
                    out,
                    "Region: {}, key: {key}, sv_id: {idx}, base_Sample: {}, insert_Sample: {}, ",
                    reference.name, b.name, a.name
                )?;
                write!(
                    out,
                    "VNTRIdxInRef: {r_id}, VNTRIdxInContig: {b_id}, IsInsertionSeqVNTR: {}, IsVNTRInRef: {r_rep}, IsVNTRInContig: {b_rep}, ",
                    e.repeat_seq
                )?;
                write!(
                    out,
                    "VNTR_LEN: {}, Non_VNTR_LEN: {other}, Total_STR_LEN: {}, Non_VNTR_rate: {rate:.6}, ",
                    e.repeat_len,
                    g.seq.len()
                )?;
                write!(
                    out,
                    "Base_absolute_BP_in_ref: {}, Base_is_INS_in_ref: Yes, base_absolute_BP_in_ref_event_len: {len}, ",
                    e.pos
                )?;
                write!(
                    out,
                    "Contig_bg_BP_in_ref: {}, Contig_ed_BP_in_ref: {}, insert_overlap_MEI_len: {mei}, ",
                    e.bounds.start, e.bounds.end
                )?;
                write!(
                    out,
                    "replacement_Distance: {dist}, replacement_Len_Diff_Ratio: {ratio:.6}, insert_bg: {}, insert_ed: {}, base_bg: {}, ",
                    g.seq.start, g.seq.end, g.bp
                )?;
                writeln!(
                    out,
                    "contig_3_1_INS_absolute_BP_in_ref: {}, nest_string: {detail}",
                    alt.map_or(-1, |n| n as i32)
                )?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn expanded(path: &Cigar, point: usize, flip: bool) -> Option<(bool, String)> {
        let mut pos = 0;
        let mut columns = Vec::new();
        for run in &path.0 {
            let op = match (flip, run.op) {
                (true, Op::Ins) => Op::Del,
                (true, Op::Del) => Op::Ins,
                (_, op) => op,
            };
            for _ in 0..run.len {
                columns.push((pos, op));
                pos += usize::from(op != Op::Ins);
            }
        }
        let center = columns.iter().position(|x| x.0 == point)?;
        let mut lo = 0;
        let mut hi = columns.len() - 1;
        let mut matches = 0;
        for i in (0..center).rev() {
            matches = if columns[i].1 == Op::Match {
                matches + 1
            } else {
                0
            };
            if matches > 50 {
                lo = i + matches;
                break;
            }
        }
        matches = 0;
        for (i, &(_, op)) in columns.iter().enumerate().skip(center + 1) {
            matches = if op == Op::Match { matches + 1 } else { 0 };
            if matches > 50 {
                hi = i - matches;
                break;
            }
        }
        let (mut total, mut errors) = (0, 0);
        let mut last = Op::Match;
        for &(_, op) in &columns[lo..=hi] {
            if op != last || matches!(op, Op::Match | Op::Diff) {
                total += 1;
                errors += usize::from(op != Op::Match);
            }
            last = op;
        }
        let (left, right) = (columns[lo].0, columns[hi].0);
        let rate = errors as f64 / total as f64;
        Some((
            right - left > 100 && rate > 0.1,
            format!("{left};{right};{rate:.6}"),
        ))
    }

    /// Column expansion is a simple independent oracle at small sizes.
    #[test]
    fn run_statistics_match_column_expansion_on_both_axes() {
        let mut state = 7523u64;
        let mut random = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as usize
        };
        for _ in 0..130 {
            let mut path = Cigar::default();
            for _ in 0..12 {
                let op = [Op::Match, Op::Diff, Op::Ins, Op::Del, Op::Match][random() % 5];
                let n = [1, 2, 5, 49, 50, 51, 101, 103][random() % 8];
                path.push(op, n);
            }
            for flip in [false, true] {
                let mut pos = 0usize;
                for run in &path.0 {
                    let n = if flip { run.query() } else { run.target() };
                    for point in [pos, pos.saturating_sub(1), pos + n / 2, pos + n] {
                        assert_eq!(
                            mismatch(&path, point, flip),
                            expanded(&path, point, flip),
                            "{path:?} at {point}, flipped={flip}"
                        );
                    }
                    pos += n;
                }
            }
        }
    }

    #[test]
    fn large_insertion_has_one_vote_and_its_own_terminal_coordinate() {
        let mut path = Cigar::default();
        path.push(Op::Match, 51);
        path.push(Op::Ins, 1_000_000_000);
        assert_eq!(
            mismatch(&path, 51, false),
            Some((false, "51;51;1.000000".into()))
        );
        assert_eq!(mismatch(&path, 52, false), None);
        assert_eq!(
            mismatch(&path, 51, true),
            Some((true, "51;1000000050;1.000000".into()))
        );
    }
}
