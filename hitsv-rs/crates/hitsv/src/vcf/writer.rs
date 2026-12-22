//! Emit calls in dictionary order. Chromosome workers never share a writer.
use crate::call::{Genotype, Support, Variant, VariantKind};
use anyhow::Result;
use std::io::Write;

fn write_counts(out: &mut dyn Write, counts: Option<Support>) -> Result<()> {
    if let Some(c) = counts {
        write!(out, "{c}:")?
    } else {
        out.write_all(b"-1,-1,-1:")?
    }
    Ok(())
}

/// Keep HitSV's historical coordinate convention for explicit alleles
/// (NovaSVRst.hpp, st_pos + ref.size()). An insertion consumes the REF
/// allele on the reference even when its estimated SVLEN is several kb.
/// Expanding END by the insertion length changes interval membership.
fn output_end(v: &Variant) -> usize {
    match v.kind {
        VariantKind::Bnd(_) => 0,
        VariantKind::Inv => v.pos + v.length() as usize,
        _ => v.pos + 1 + v.reference.len(),
    }
}

pub struct CallWriter {
    phased: bool,
    annotate: bool,
    pub id: usize,
    pub regions: usize,
}

impl CallWriter {
    pub fn new(phased: bool, annotate: bool) -> Self {
        Self {
            phased,
            annotate,
            id: 0,
            regions: 0,
        }
    }

    pub fn header(&self, out: &mut dyn Write, dict: &[(String, usize)]) -> Result<()> {
        super::header::calls(out, dict, self.annotate)
    }

    /// Write one completed chromosome. Record IDs advance only for
    /// emitted genotypes. A stored batch offset maintains phase orientation
    /// across sorting and duplicate removal. Candidate tags are INFO only.
    pub fn batch(&mut self, out: &mut dyn Write, name: &str, calls: &[Variant]) -> Result<()> {
        // Fallback orientation is shared by each upstream output batch,
        // independent of worker completion order and annotation.
        let chromosome_base = self.id;
        for v in calls {
            if v.gt == Genotype::Ref {
                continue;
            }
            self.id += 1;
            let len = v.length();
            let pos = v.pos + 1;
            let end = output_end(v);
            let typ = v.kind.name();
            write!(
                out,
                "{name}\t{pos}\t{}_{name}_{typ}_{pos}_{end}_{}\t",
                self.id,
                len.unsigned_abs()
            )?;
            if len < -50_000 {
                out.write_all(&v.reference[..1])?;
                out.write_all(b"\t<DEL>")?;
            } else {
                out.write_all(&v.reference)?;
                out.write_all(b"\t")?;
                out.write_all(&v.alternate)?;
            }
            let (qual, gq) = match v.vntr {
                Some((q, _)) => (q, q),
                None => v
                    .long
                    .or(v.short)
                    .unwrap_or_default()
                    .quality(v.gt, v.imprecise),
            };
            let gq = v.competition.map_or(gq, |c| c.gq);
            let filter = v.filter_label();
            write!(out, "\t{qual}\t{filter}\t")?;
            if let VariantKind::Bnd(kind) = v.kind {
                if v.imprecise {
                    out.write_all(b"IMPRECISE;")?
                }
                write!(out, "SVTYPE=BND;BND_TYPE={kind}")?;
            } else {
                write!(out, "SVTYPE={typ};END={end};SVLEN={len}")?;
                if v.imprecise {
                    out.write_all(b";IMPRECISE")?
                }
                if let Some((_, pass)) = v.vntr {
                    out.write_all(b";VNTR")?;
                    if !pass {
                        out.write_all(b";VNTR_DepthLow")?
                    }
                }
            }
            write!(out, ";SIGNAL_REGION={name}:{}-{}", v.signal.0, v.signal.1)?;
            if let Some(c) = &v.contig
                && len.unsigned_abs() >= 10
                && !c.path.0.is_empty()
            {
                write!(
                    out,
                    ";CONTIG_POSITION={name}:{};CIGAR={};CONTIG=",
                    c.start, c.path
                )?;
                out.write_all(&c.bases)?;
            }
            if self.annotate
                && let Some(tag) = v.candidate
            {
                write!(out, ";HITSV_CAND={}", tag.label())?;
            }
            let phase = self.phased.then(|| {
                let base = chromosome_base + v.phase_offset;
                let first = !((base as f64 * 1.897239) as usize).is_multiple_of(2);
                v.local
                    .filter(|l| l.ploidy > 1)
                    .map_or_else(|| v.competition.map_or(first, |c| c.first), |l| l.hap == 0)
            });
            write!(out, "\tGT:GQ:LR:SR:SL:IF\t{}:{gq}:", v.gt.text(phase))?;
            write_counts(out, v.long)?;
            write_counts(out, v.short)?;
            write!(out, "{}:", v.suggested)?;
            if let Some(l) = v.local {
                writeln!(
                    out,
                    "{},{},{},{},{}",
                    self.regions + l.region,
                    l.hap,
                    l.ploidy,
                    l.index,
                    l.count
                )?;
            } else {
                out.write_all(b"-1,-1,-1,-1,-1\n")?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn estimated_insertion_length_never_consumes_reference() {
        let mut v = Variant::new(99, vec![b'A'], vec![b'A'; 52], (0, 200));
        assert_eq!(output_end(&v), 101);
        v.imprecise = true;
        v.suggested = 7451;
        assert_eq!(v.length(), 51);
        assert_eq!(v.suggested, 7451);
        assert_eq!(output_end(&v), 101);
        v.reference.extend_from_slice(b"CG");
        assert_eq!(output_end(&v), 103);
        let d = Variant::new(99, vec![b'A'; 52], vec![b'A'], (0, 200));
        assert_eq!(output_end(&d), 152);
    }
}
