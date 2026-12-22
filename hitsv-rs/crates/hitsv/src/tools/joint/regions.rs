//! Project contig paths onto local reference intervals and group the enclosed events.
use super::{Analysis, Contig, Event, GAP, Gap};
use crate::alignment::Op;
use anyhow::Result;
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    io::Write,
    ops::Range,
};

impl Contig {
    /// Include an insertion exactly when its left boundary is in the region.
    fn subsequence(&self, region: &Range<usize>) -> String {
        let mut sequence = String::new();
        let (mut q, mut t) = (0, 0);
        for &run in &self.path().0 {
            if run.paired() {
                let a = region.start.max(t);
                let b = region.end.min(t + run.len);
                if a < b {
                    sequence.push_str(&self.seq[q + a - t..q + b - t]);
                }
            } else if run.op == Op::Ins && region.contains(&t) {
                sequence.push_str(&self.seq[q..q + run.len]);
            }
            t += run.target();
            q += run.query();
        }
        sequence
    }
}

impl Gap {
    fn in_region(&self, region: &Range<usize>, n: usize) -> bool {
        let bounds = if self.insertion {
            self.bp..self.bp + 1
        } else {
            self.seq.clone()
        };
        bounds.start >= GAP
            && bounds.end + GAP <= n
            && (region.contains(&bounds.start) || region.contains(&bounds.end))
    }
}

#[derive(Default)]
struct Partition {
    members: BTreeMap<usize, Vec<usize>>,
    sources: BTreeMap<usize, Vec<usize>>,
    counts: [usize; 5],
    repeat_only: usize,
    positions: Vec<usize>,
}

impl Analysis {
    fn complex_regions(&self) -> HashSet<usize> {
        let reference = &self.contigs[0];
        let mut result = HashSet::new();
        for cmp in &self.comparisons {
            let mut seen = HashSet::new();
            for e in &cmp.events {
                if reference.repeated.get(e.pos) == Some(&false) {
                    let idx = reference.regions.partition_point(|r| r.end <= e.pos);
                    if !seen.insert(idx) {
                        result.insert(idx);
                    }
                }
            }
        }
        result
    }

    fn partition(
        &self,
        r: &Range<usize>,
        repeat: bool,
        pairs: &HashMap<(usize, usize), &[Event]>,
    ) -> Partition {
        let mut p = Partition::default();
        p.counts[1] = pairs
            .values()
            .flat_map(|v| v.iter())
            .filter(|e| e.kind == 1 && r.contains(&e.pos))
            .count();
        for (idx, cl) in self.clusters.iter().enumerate() {
            let mut target = idx;
            let mut novel = false;
            let mut pos = Vec::new();
            for prev in 0..idx {
                let mut differs = false;
                if let Some(events) = pairs.get(&(cl[0], prev)) {
                    for e in events.iter().filter(|e| e.kind != 1 && r.contains(&e.pos)) {
                        p.counts[e.kind] += 1;
                        differs = true;
                        if e.kind == 3 {
                            pos.push(e.pos);
                        }
                        if e.kind == 4 {
                            novel = true;
                        }
                    }
                }
                if !differs {
                    target = prev;
                    break;
                }
            }
            if target == idx && !repeat {
                p.repeat_only += usize::from(!novel);
                p.positions.extend(pos);
            }
            p.members.entry(target).or_default().extend_from_slice(cl);
            p.sources.entry(target).or_default().push(idx);
        }
        p
    }

    /// Project events to the first contig and summarize the entire
    /// alignment and its subregions. Homozygous sample contigs contribute
    /// two copies when computing the regional totals.
    pub(super) fn regions(&self, csv: bool, out: &mut dyn Write) -> Result<()> {
        let reference = &self.contigs[0];
        let complex = self.complex_regions();
        let mut regions = vec![(None, 0..reference.seq.len() + 1, false)];
        for repeat in [true, false] {
            for (i, r) in reference
                .regions
                .iter()
                .enumerate()
                .filter(|(_, r)| reference.repeated[r.start] == repeat)
            {
                regions.push((Some(i), r.clone(), repeat));
            }
        }
        let pairs = self
            .comparisons
            .iter()
            .map(|c| ((c.query, c.target_group), c.events.as_slice()))
            .collect::<HashMap<_, _>>();
        writeln!(
            out,
            "{}",
            if csv {
                "csv_subregion_detail"
            } else {
                "sub_region_detail"
            }
        )?;
        for (id, r, repeat) in regions {
            let tag = id.map_or_else(|| "FULL".to_owned(), |i| i.to_string());
            let (lo, hi) = (r.start, r.end - 1);
            let mut total = 0;
            let mut sv = 0;
            let mut multiple = 0;
            for (i, c) in self
                .contigs
                .iter()
                .enumerate()
                .skip(1)
                .filter(|(_, c)| c.mapping.is_some())
            {
                let weight = 1 + usize::from(c.hom);
                let events = self.to_ref[i]
                    .iter()
                    .filter(|g| g.in_region(&r, reference.seq.len()));
                let n = events.clone().count();
                total += weight;
                if n > 0 {
                    sv += weight;
                }
                if n > 1 {
                    multiple += weight;
                }
                if csv {
                    write!(
                        out,
                        "region=Subregion_{tag}_{lo}-{hi};SAMPLE={};SV_NUM={n};CON={};SV=",
                        c.name,
                        c.subsequence(&r)
                    )?;
                    for g in events {
                        write!(out, "1->{}^", g.seq.len())?;
                    }
                    writeln!(out)?;
                }
            }
            if csv {
                continue;
            }
            let p = self.partition(&r, repeat, &pairs);
            let label = if repeat { "VNTR" } else { "NON-VNTR" };
            let is_csv = u8::from(id.is_some_and(|i| complex.contains(&i)));
            write!(
                out,
                "AT_subregion {}_{lo}_{hi}_{label}{tag} : cluster_size {}, hom-ref_size {} ",
                reference.name,
                p.members.len(),
                p.members[&0].len()
            )?;
            write!(
                out,
                "is_CSV_sub_region: {is_csv} sv_type_count: {:?} non_vntr_sv_type_sum_size: {} ",
                p.counts,
                complex.len()
            )?;
            write!(
                out,
                "used_hap_number: {} vr_len: {} cluster_size_with_ONLY_Insert_VNTR_svs: {}  ",
                p.members.values().map(Vec::len).sum::<usize>(),
                hi - lo,
                p.repeat_only
            )?;
            writeln!(
                out,
                "total_contig_number: {total} with_SV_contig_number: {sv} with_CSV_contig_number: {multiple}"
            )?;
            writeln!(
                out,
                "type_VINV_GREEN_sv_base_absolute_BP_in_ref: {:?}",
                p.positions
            )?;
            for (title, rows) in [
                ("sub_cluster_detail", p.members),
                ("sub_cluster_all_ori_clu", p.sources),
            ] {
                writeln!(out, "Debug: {title} contents:")?;
                for (idx, list) in rows {
                    writeln!(out, "  {idx}: {list:?}")?;
                }
            }
        }
        Ok(())
    }
}
