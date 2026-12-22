//! Decode optional -Y calls independently of short/long evidence selection.
use super::{Genotype, Support, Variant, VariantKind};
use crate::vcf;
use anyhow::{Context, Result, ensure};
use std::{collections::HashMap, ops::Range, path::Path};

/// FORMAT/SR is an Integer triple. Older inputs can omit the third
/// count and HitSV uses negative values to mark unavailable support.
fn support(field: Option<&str>) -> Result<Support> {
    let Some(field) = field else {
        return Ok(Support::default());
    };
    let mut values = field
        .split(',')
        .map(|s| s.parse::<i32>().map(|v| v.max(0) as usize));
    let counts = Support {
        reference: values.next().context("missing SR reference count")??,
        alternate: values.next().context("missing SR alternate count")??,
        unknown: values.next().transpose()?.unwrap_or_default(),
    };
    ensure!(values.next().is_none(), "too many SR counts");
    Ok(counts)
}

/// HitSV writes POS at the first inverted base and END at the last.
/// Equal-sized literal alleles have a zero delta but a nonzero span.
fn inversion_span(record: &vcf::Record<'_>, length: i64) -> Result<i64> {
    if record.alternate != "<INV>" {
        ensure!(
            record.reference.len() == record.alternate.len(),
            "unequal literal INV alleles"
        );
        return Ok(record.reference.len() as i64);
    }
    // Record::length derives END - POS for a symbolic gap without SVLEN.
    let from_end = record.info("SVLEN").is_none_or(|n| n == ".");
    let span = length + i64::from(from_end);
    ensure!((1..=i32::MAX as i64).contains(&span), "invalid INV span");
    Ok(span)
}

#[derive(Default)]
pub(in crate::call) struct Imported(HashMap<String, Vec<Variant>>);
impl Imported {
    /// Read the first sample from a biallelic -Y short-call VCF.
    /// Retain non-reference genotypes and their SR counts. Breakends and
    /// records without an alternate sequence are excluded.
    pub fn load(path: &Path) -> Result<Self> {
        let mut imported = Self::default();
        vcf::visit(path, |r| {
            if r.info("SVTYPE") == Some("BND") || r.alternate == "." {
                return Ok(());
            }
            ensure!(
                !r.alternate.contains(','),
                "-Y expects biallelic HitSV calls"
            );
            let gt = match r
                .sample(0, "GT")
                .unwrap_or(".")
                .split(['|', '/'])
                .filter(|&s| s == "1")
                .count()
            {
                2 => Genotype::Alt,
                1 => Genotype::Het,
                _ => return Ok(()),
            };
            let mut v = Variant::new(
                r.pos,
                r.reference.as_bytes().to_vec(),
                r.alternate.as_bytes().to_vec(),
                (r.pos, r.pos),
            );
            v.gt = gt;
            v.short = Some(support(r.sample(0, "SR"))?);
            v.suggested = r.length()?;
            // HITSV_CAND is only a downstream annotation. Use the native
            // SVTYPE or literal symbol when restoring an inversion.
            if r.info("SVTYPE") == Some("INV") || r.alternate == "<INV>" {
                v.kind = VariantKind::Inv;
                v.suggested = inversion_span(r, v.suggested)?;
            } else if r.alternate.starts_with('<') {
                v.kind = if v.suggested < 0 {
                    VariantKind::Del
                } else {
                    VariantKind::Ins
                };
                v.imprecise = true;
            }
            if r.info("VNTR").is_some() {
                v.vntr = Some((
                    if r.filter == "PASS" { 30 } else { 0 },
                    r.info("VNTR_DepthLow").is_none(),
                ));
            }
            if let Some(calls) = imported.0.get_mut(r.chrom) {
                calls.push(v);
            } else {
                imported.0.insert(r.chrom.to_owned(), vec![v]);
            }
            Ok(())
        })?;
        for calls in imported.0.values_mut() {
            calls.sort_by_key(|v| v.pos);
        }
        Ok(imported)
    }
    pub fn region(&self, name: &str, block: Range<usize>, genome: &[u8]) -> Result<Vec<Variant>> {
        let Some(calls) = self.0.get(name) else {
            return Ok(vec![]);
        };
        let mut calls = calls[calls.partition_point(|v| v.pos < block.start)
            ..calls.partition_point(|v| v.pos < block.end)]
            .to_vec();
        for v in &mut calls {
            if v.kind == VariantKind::Inv {
                ensure!(
                    v.suggested as usize <= genome.len() - v.pos,
                    "inversion exceeds reference on {name}"
                );
            }
            if v.alternate == b"<DEL>" {
                v.reference = genome
                    .get(v.pos..v.pos + 1 + v.suggested.unsigned_abs() as usize)
                    .context("symbolic deletion exceeds reference")?
                    .to_vec();
                v.alternate = v.reference[..1].to_vec();
                v.imprecise = false;
            }
        }
        Ok(calls)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symbolic_inversion_includes_both_endpoints() -> Result<()> {
        let r = vcf::Record::parse("test\t41\t.\tA\t<INV>\t.\tPASS\tEND=90")?;
        assert_eq!(inversion_span(&r, r.length()?)?, 50);
        let r = vcf::Record::parse("test\t41\t.\tA\t<INV>\t.\tPASS\tSVLEN=-10")?;
        assert!(inversion_span(&r, r.length()?).is_err());
        Ok(())
    }

    #[test]
    fn support_counts_are_bounded_before_quality_scoring() -> Result<()> {
        assert_eq!(support(Some("-1,-1,-1"))?, Support::default());
        assert_eq!(support(Some("7,8"))?.unknown, 0);
        assert_eq!(support(Some("7,8,9"))?.unknown, 9);
        for field in ["2", "1,2,3,4", "1,2,9223372036854775807"] {
            assert!(support(Some(field)).is_err(), "{field}");
        }
        Ok(())
    }
}
