//! Pairwise SV comparison and clustering for one interval (FC_joint_ana).
//! Paths are query (contig) against target. Ranges are half-open locally,
//! including where the old tabular reports expose inclusive coordinates.
mod input;
mod nested;
mod regions;
mod report;

use self::input::Contig;
use crate::{
    alignment::{Aligner, Op, Path as Cigar, Preset},
    io,
};
use anyhow::{Context, Result, ensure};
use std::{collections::HashSet, io::Write, ops::Range, path::Path};

const GAP: usize = 50;
/// Joint uses the longer input length for both radius and Z-drop. Preserve
/// that scoring rule without silently truncating a value that cannot fit.
const JOINT_MAX_LEN: usize = u16::MAX as usize;

#[derive(Clone, Debug, PartialEq, Eq)]
struct Gap {
    insertion: bool,
    base: usize,
    inserted: usize,
    bp: usize,
    seq: Range<usize>,
}

/// Report gaps of at least 50 bases between two exact anchors.
/// Normalize a deletion as an insertion viewed from the other sequence,
/// so each event carries both the breakpoint and the inserted interval.
fn gaps(path: &Cigar, t: usize, q: usize, shift: usize) -> Vec<Gap> {
    let anchor = |op: &crate::alignment::Run| op.op == Op::Match && op.len >= GAP;
    let Some(begin) = path.0.iter().position(anchor) else {
        return vec![];
    };
    let end = path.0.iter().rposition(anchor).unwrap_or(begin);
    let (mut x, mut y) = (shift, 0);
    let mut events = Vec::new();
    for (i, &run) in path.0.iter().enumerate() {
        if i > begin && i < end && run.len >= GAP && !run.paired() {
            let insertion = run.op == Op::Ins;
            let (base, inserted, bp, start) = if insertion {
                (t, q, x, y)
            } else {
                (q, t, y, x)
            };
            events.push(Gap {
                insertion,
                base,
                inserted,
                bp,
                seq: start..start + run.len,
            });
        }
        x += run.target();
        y += run.query();
    }
    events
}

/// A point immediately before a deletion belongs on its left edge. For
/// points inside inserted sequence report the entire enclosing event length.
fn project(path: &Cigar, point: usize) -> (usize, Option<usize>) {
    let (mut q, mut t) = (0, 0);
    for &run in &path.0 {
        if run.op == Op::Del && q == point {
            return (t, None);
        }
        if point < q + run.query() {
            return if run.op == Op::Ins {
                (t, Some(run.len))
            } else {
                (t + point - q, None)
            };
        }
        q += run.query();
        t += run.target();
    }
    (t, None)
}

impl Contig {
    fn path(&self) -> &Cigar {
        self.mapping
            .as_ref()
            .expect("only mapped contigs are clustered")
    }
    fn repeats(&self) -> impl Iterator<Item = &Range<usize>> {
        self.regions.iter().filter(|r| self.repeated[r.start])
    }

    fn nearest_repeat(&self, pos: usize) -> Option<(usize, &Range<usize>)> {
        self.repeats()
            .map(|r| {
                (
                    r.start
                        .saturating_sub(pos)
                        .max(pos.saturating_sub(r.end - 1)),
                    r,
                )
            })
            .min_by_key(|x| x.0)
    }
}

struct Event {
    gap: Gap,
    pos: usize,
    bounds: Range<usize>,
    nested: Option<usize>,
    repeat_len: usize,
    repeat_seq: bool,
    kind: usize,
}

fn shared_kmers(a: &str, b: &str) -> usize {
    let kmers = b.as_bytes().windows(10).collect::<HashSet<_>>();
    a.as_bytes()
        .windows(10)
        .filter(|k| kmers.contains(*k))
        .count()
}

impl Event {
    fn classify(gap: Gap, c: &[Contig], ont: bool) -> Result<Self> {
        let base = &c[gap.base];
        let inserted = &c[gap.inserted];
        ensure!(
            gap.bp < base.seq.len() && gap.seq.end <= inserted.seq.len(),
            "aligned gap extends outside its sequence"
        );
        let (pos, nested) = if gap.inserted == 0 {
            (gap.seq.start, None)
        } else {
            project(base.path(), gap.bp)
        };
        let bounds =
            project(inserted.path(), gap.seq.start).0..project(inserted.path(), gap.seq.end).0;
        let repeat_len = inserted.repeat_length(&gap.seq);
        let other = gap.seq.len() - repeat_len; // Allow up to 20% nonrepeat, 60% for ONT.
        let repeat_seq = other <= 200 && other * 5 <= gap.seq.len() * if ont { 3 } else { 1 };
        let in_repeat = c[0].repeated.get(pos).copied().unwrap_or(false);
        let mut kind = if in_repeat { 1 } else { 3 } + usize::from(!repeat_seq);
        if kind == 3 {
            if let Some((1..=29, r)) = c[0].nearest_repeat(pos)
                && shared_kmers(&inserted.seq[gap.seq.clone()], &c[0].seq[r.clone()]) >= 5
            {
                kind = 1;
            } else if inserted.trf.iter().any(|r| {
                r.interval.start <= gap.seq.start
                    && r.interval.end >= gap.seq.end
                    && r.period >= 50.
                    && r.copies <= 2.5
            }) {
                kind = 4;
            }
        }
        Ok(Self {
            gap,
            pos,
            bounds,
            nested,
            repeat_len,
            repeat_seq,
            kind,
        })
    }
}

struct Comparison {
    group: usize,
    target_group: usize,
    target: usize,
    query: usize,
    path: Cigar,
    shift: usize,
    events: Vec<Event>,
    first_id: usize,
    new_cluster: bool,
}

struct Analysis {
    contigs: Vec<Contig>,
    clusters: Vec<Vec<usize>>,
    comparisons: Vec<Comparison>,
    to_ref: Vec<Vec<Gap>>,
}

fn align(worker: &mut Aligner, q: &str, t: &str) -> Result<Cigar> {
    let n = q.len().max(t.len());
    if q == t {
        let mut path = Cigar::default();
        path.push(Op::Match, n);
        return Ok(path);
    }
    Ok(worker
        .align(
            q.as_bytes(),
            t.as_bytes(),
            Preset::Joint.scoring(),
            n,
            n.try_into()?,
        )?
        .path)
}

impl Analysis {
    /// Compare each new contig against existing representatives in order.
    /// Only a complete query path with no disqualifying event can join a
    /// group. Keep all comparisons for the pairwise and nested reports.
    fn cluster(mut contigs: Vec<Contig>, ont: bool, worker: &mut Aligner) -> Result<Self> {
        ensure!(
            contigs[0].seq.len() <= JOINT_MAX_LEN,
            "joint reference exceeds the Z-drop range ({JOINT_MAX_LEN} bases)"
        );
        let mut to_ref = vec![vec![]; contigs.len()];
        for i in 0..contigs.len() {
            let c = &contigs[i];
            if c.seq.len() > JOINT_MAX_LEN {
                tracing::warn!(name=%c.name,length=c.seq.len(),"contig exceeds joint Z-drop range");
                continue;
            }
            let path = align(worker, &c.seq, &contigs[0].seq)
                .with_context(|| format!("mapping {}", c.name))?;
            if path.consumed() != (c.seq.len(), contigs[0].seq.len()) {
                tracing::warn!(name=%c.name,"incomplete alignment to reference");
                continue;
            }
            to_ref[i] = gaps(&path, 0, i, 0);
            contigs[i].mapping = Some(path);
        }
        let mut clusters = vec![vec![0usize]];
        let mut comparisons = Vec::new();
        let mut first_id = 1;
        for (query, c) in contigs.iter().enumerate().skip(1) {
            let Some(mapping) = &c.mapping else {
                continue;
            };
            let mut order = (0..clusters.len()).collect::<Vec<_>>();
            order.sort_by_key(|&i| (i != 0, std::cmp::Reverse(clusters[i].len()), i));
            let first = comparisons.len();
            let mut matched = false;
            for target_group in order {
                let target = clusters[target_group][0];
                let mut path = if target == 0 {
                    mapping.clone()
                } else {
                    align(worker, &c.seq, &contigs[target].seq)?
                };
                let shift = path.adjust(15);
                let events = gaps(&path, target, query, shift)
                    .into_iter()
                    .map(|g| Event::classify(g, &contigs, ont))
                    .collect::<Result<Vec<_>>>()?;
                // The C predicate isNonVntrInsertType() treats types 2, 3
                // and 4 as differences, including repeats at a new locus.
                matched = events.iter().all(|e| e.kind == 1) && path.consumed().0 == c.seq.len();
                let n = events.len();
                comparisons.push(Comparison {
                    group: clusters.len(),
                    target_group,
                    target,
                    query,
                    path,
                    shift,
                    events,
                    first_id,
                    new_cluster: false,
                });
                first_id += n;
                if matched {
                    clusters[target_group].push(query);
                    break;
                }
            }
            if !matched {
                for cmp in &mut comparisons[first..] {
                    cmp.new_cluster = true;
                }
                clusters.push(vec![query]);
            }
        }
        Ok(Self {
            contigs,
            clusters,
            comparisons,
            to_ref,
        })
    }
}

pub(super) fn run(
    fasta: &Path,
    rm: &Path,
    trf: &Path,
    platform: &str,
    budget: usize,
    out: &mut dyn Write,
) -> Result<()> {
    for name in LOGS {
        io::check_output(Path::new(name), &[fasta, rm, trf])?;
    }
    let data = Analysis::cluster(
        input::load(fasta, rm, trf)?,
        platform == "ONT",
        &mut Aligner::new(budget)?,
    )?;
    writeln!(
        out,
        "LOG: mapping_right contig number: {} ,total contig number: {}",
        data.contigs.iter().filter(|c| c.mapping.is_some()).count(),
        data.contigs.len()
    )?;
    for cmp in &data.comparisons {
        for e in &cmp.events {
            if e.repeat_seq
                && !data.contigs[0]
                    .repeated
                    .get(e.pos)
                    .copied()
                    .unwrap_or(false)
            {
                writeln!(
                    out,
                    "SV_VNTR_INSERT_IN_NON_VNTR {}{}",
                    data.contigs[e.gap.base].name, data.contigs[e.gap.inserted].name
                )?;
            }
        }
    }
    for name in LOGS {
        io::output(Path::new(name), |file| data.write(name, file))?;
        writeln!(out, "Contig information logged successfully./{name}")?;
    }
    Ok(())
}

pub const LOGS: [&str; 14] = [
    "CSV.main.log",
    "sub_region_detail.log",
    "csv_subregion_detail.log",
    "cluster.main.log",
    "cluster.ANNO.RM.log",
    "cluster.ANNO.TRF.log",
    "contig_VNTR_AND_ANNO.log",
    "var.main_NC.log",
    "var.anno_TRF_RM_NC.log",
    "contig.main_NC.log",
    "var.main.log",
    "var.anno_TRF_RM.log",
    "contig.main.log",
    "nestedStructures.log",
];

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn joint_handles_long_thin_windows_without_truncating_zdrop() -> Result<()> {
        let mut worker = Aligner::new(crate::alignment::DEFAULT_BUDGET)?;
        let q = "A".repeat(50_001);
        let path = align(&mut worker, &q, "A")?;
        assert_eq!(path.consumed(), (q.len(), 1));
        assert!(align(&mut worker, &"A".repeat(JOINT_MAX_LEN + 1), "A").is_err());
        Ok(())
    }

    #[test]
    fn gap_anchors_and_projection() {
        let mut p = Cigar::default();
        for (op, n) in [
            (Op::Ins, 71),
            (Op::Match, 60),
            (Op::Ins, 50),
            (Op::Match, 55),
            (Op::Del, 92),
            (Op::Match, 70),
            (Op::Del, 55),
        ] {
            p.push(op, n);
        }
        let g = gaps(&p, 0, 1, 0);
        assert_eq!(g.len(), 2);
        assert_eq!(g[0].seq, 131..181);
        assert_eq!(g[1].seq, 115..207);
        assert_eq!(project(&p, 160), (60, Some(50)));
        assert_eq!(project(&p, 236), (115, None));
        assert_eq!(project(&p, 237), (208, None));
    }
}
