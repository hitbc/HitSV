//! Machine-readable reports used by the original clustering scripts.
use super::{Analysis, Contig, Event, input::overlap};
use anyhow::Result;
use std::io::Write;

impl Analysis {
    pub(super) fn write(&self, name: &str, out: &mut dyn Write) -> Result<()> {
        match name {
            "sub_region_detail.log" | "csv_subregion_detail.log" => {
                self.regions(name.starts_with("csv_"), out)
            }
            "nestedStructures.log" => self.nested(out),
            "CSV.main.log"
            | "cluster.main.log"
            | "cluster.ANNO.RM.log"
            | "cluster.ANNO.TRF.log" => self.cluster_report(name, out),
            "contig_VNTR_AND_ANNO.log" => self.masks(out),
            _ => self.comparison_report(name, out),
        }
    }

    fn cluster_report(&self, name: &str, out: &mut dyn Write) -> Result<()> {
        let csv = name == "CSV.main.log";
        let main = name == "cluster.main.log";
        let rm = name == "cluster.ANNO.RM.log";
        let mode = if rm { "RM" } else { "TRF" };
        if csv {
            writeln!(
                out,
                "Cluster list information:\nTotal number of clusters: {}\n\nclusters AC:",
                self.clusters.len()
            )?;
            for (i, m) in self.clusters.iter().enumerate() {
                writeln!(out, "Cluster {i} has {} elements", m.len())?;
            }
            writeln!(out, "\nclusters detail:")?;
        } else if main {
            writeln!(
                out,
                "Contig_Name\tCluster_ID\tAlignment_Info\n----------------------------------------"
            )?;
        } else {
            writeln!(out, "cluster_ANNO_log_{mode}")?;
        }
        for (i, m) in self.clusters.iter().enumerate() {
            if csv || main {
                writeln!(out, "Cluster {i} has {} elements", m.len())?;
            }
            if csv {
                write!(out, "Contig_N: {:3}\t", m.len())?;
            }
            for &j in m {
                let c = &self.contigs[j];
                if csv {
                    let label = if j == 0 {
                        "REF REF REF"
                    } else {
                        "SR  99 CL   0 CR   0"
                    };
                    writeln!(out, "contig_ID {j:4} contig_len {:6} {label}", c.seq.len())?;
                } else if main {
                    writeln!(out, "CLU_MAIN_{j}\t{}\t{}\t{}\t", c.name, c.path(), c.seq)?;
                } else {
                    let prefix = format!("[CLU_ANNO_{i}_{j}_{mode}] ");
                    if rm {
                        writeln!(
                            out,
                            "{prefix}{} RM anno: rm_l.size() {}",
                            c.name,
                            c.rm.len()
                        )?;
                        for r in &c.rm {
                            writeln!(out, "{prefix}{}", r.summary)?;
                        }
                    } else {
                        writeln!(
                            out,
                            "{prefix}{} TRF anno trf_l.size() {}",
                            c.name,
                            c.trf.len()
                        )?;
                        for r in &c.trf {
                            writeln!(out, "{prefix}{}", r.summary)?;
                        }
                    }
                }
            }
            if csv || main {
                writeln!(out)?;
            }
        }
        Ok(())
    }

    fn masks(&self, out: &mut dyn Write) -> Result<()> {
        for c in &self.contigs {
            let intervals = |rep: bool, label: &str| {
                c.regions
                    .iter()
                    .filter(|r| c.repeated[r.start] == rep)
                    .map(|r| format!("{},{},{label}", r.start, r.end - 1))
                    .collect::<Vec<_>>()
                    .join(";")
            };
            let rm =
                c.rm.iter()
                    .map(|r| format!("{},{},{}", r.interval.start, r.interval.end, r.family))
                    .collect::<Vec<_>>()
                    .join(";");
            writeln!(
                out,
                "{}\tVNTR-ANNO:\t{}\tNON-VNTR-ANNO:\t{}\tRM-ANNO:\t{rm}\tEND",
                c.name,
                intervals(true, "VNTR"),
                intervals(false, "NON_VNTR")
            )?;
        }
        Ok(())
    }

    fn comparison_report(&self, name: &str, out: &mut dyn Write) -> Result<()> {
        let nc = name.ends_with("_NC.log");
        let contig = name.starts_with("contig.");
        let anno = name.starts_with("var.anno");
        writeln!(
            out,
            "{}",
            if contig {
                "main_contig_log"
            } else if anno {
                "var_ANNO_log"
            } else {
                "var_log"
            }
        )?;
        for cmp in self.comparisons.iter().filter(|c| !nc || c.new_cluster) {
            let prefix = format!("CLU_CMP_{}_{}", cmp.group, cmp.target_group);
            if contig {
                let t = &self.contigs[cmp.target];
                let q = &self.contigs[cmp.query];
                writeln!(
                    out,
                    "{prefix}\tsuggest_st_pos\t{}\t{}\t{}\t{}\t{}\t{}\t",
                    cmp.shift, cmp.path, t.name, t.seq, q.name, q.seq
                )?;
            } else {
                for (i, e) in cmp.events.iter().enumerate() {
                    let label = format!("{prefix}-{}", cmp.first_id + i);
                    let c = &self.contigs[e.gap.inserted];
                    if anno {
                        e.report(&label, &self.contigs, out)?;
                    } else {
                        writeln!(
                            out,
                            "{label}\t{}\tBG_POS_{}\t{}",
                            c.name,
                            e.gap.seq.start,
                            &c.seq[e.gap.seq.clone()]
                        )?;
                    }
                }
            }
        }
        Ok(())
    }
}

impl Event {
    fn report(&self, id: &str, c: &[Contig], out: &mut dyn Write) -> Result<()> {
        let g = &self.gap;
        let b = &c[g.base];
        let a = &c[g.inserted];
        let r = &g.seq;
        let bp = g.bp;
        let seq = &a.seq[r.clone()];
        write!(
            out,
            "[{id}] base_contig: {}, insert_contig: {}, ANATYPE: {}, is_INS: {}, ",
            b.name,
            a.name,
            self.kind,
            u8::from(g.insertion)
        )?;
        write!(
            out,
            "base_R: [{bp}-{}], base_BP: {bp}, base_len: 1, insert_R: [{}-{}], insert_len: {}, ",
            bp + 1,
            r.start,
            r.end,
            r.len()
        )?;
        write!(
            out,
            "VNTR_LEN: {}, NO_VNTR_LEN: {}, insert_STR: {seq}, base_STR: {}, ",
            self.repeat_len,
            r.len() - self.repeat_len,
            &b.seq[bp..bp + 1]
        )?;
        writeln!(
            out,
            "base_absolute_BP_in_ref: {}, contig_bg_absolute_BP_in_ref: {}, contig_ed_absolute_BP_in_ref: {}",
            self.pos, self.bounds.start, self.bounds.end
        )?;
        writeln!(out, "[{id}] insert_STR: {seq}")?;
        // This field is TRF-only. The combined VNTR length above also
        // counts RepeatMasker simple repeats and satellites.
        let mask = r
            .clone()
            .map(|p| {
                if a.trf.iter().any(|x| x.interval.contains(&p)) {
                    '0'
                } else {
                    '1'
                }
            })
            .collect::<String>();
        writeln!(out, "[{id}] trf_mask  : {mask}")?;
        let rm =
            a.rm.iter()
                .filter(|x| overlap(r, &x.interval) > 0)
                .collect::<Vec<_>>();
        let trf = a
            .trf
            .iter()
            .filter(|x| overlap(r, &x.interval) > 0)
            .collect::<Vec<_>>();
        writeln!(
            out,
            "[{id}]  insert_rm_overlap_l.size(): {} insert_trf_overlap_l.size(): {}",
            rm.len(),
            trf.len()
        )?;
        for r in rm {
            writeln!(out, "[{id}] [insert_rm]{}", r.summary)?;
        }
        for r in trf {
            writeln!(out, "[{id}] [insert_trf]{}", r.summary)?;
        }
        writeln!(out)?;
        Ok(())
    }
}
