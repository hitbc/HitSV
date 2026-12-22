//! Group comparable calls across samples and retain the original allele and
//! phased GT codes for the subsequent short-read force-calling step.
use super::{Cohort, Sample, Site};
use crate::{io, vcf};
use anyhow::{Context, Result, ensure};
use std::{
    collections::{BTreeMap, HashSet},
    io::{BufRead, Write},
    path::{Path, PathBuf},
};

/// Only the merge command needs to retain a list of samples per allele.
struct Merged {
    site: Site,
    samples: Vec<Sample>,
}

/// Encoded alleles as in bcf_get_genotypes. The second low bit in a
/// diploid GT is set only for a phased separator.
pub(super) fn encode(gt: &str) -> Result<[u32; 2]> {
    let mut values = [0; 2];
    for (i, x) in gt.split(['|', '/']).enumerate() {
        ensure!(i < 2, "expected haploid or diploid genotype");
        let phased = u32::from(i == 1 && gt.contains('|'));
        values[i] = match x {
            "." => phased,
            "0" => 2 + phased,
            "1" => 4 + phased,
            _ => anyhow::bail!("invalid biallelic GT {gt}"),
        };
    }
    Ok(values)
}

fn similar(a: &Site, b: &Site, complex: bool) -> bool {
    if a.pos != b.pos || a.tid != b.tid || a.len.signum() != b.len.signum() {
        return false;
    }
    let within =
        |x: u64, y: u64| x as u128 * 9 < (y as u128) * 10 && x as u128 * 11 > (y as u128) * 10;
    if complex {
        within(a.alt.len() as u64, b.alt.len() as u64)
    } else if a.alt.len().max(b.alt.len()) < 400 {
        a.len == b.len
    } else {
        within(a.len.unsigned_abs(), b.len.unsigned_abs())
    }
}

fn sample_order(path: &Path) -> Result<Vec<String>> {
    for line in io::reader(path)?.lines() {
        let line = line?;
        if line.starts_with("#CHROM\t") {
            let samples = line
                .split('\t')
                .skip(9)
                .map(str::to_owned)
                .collect::<Vec<_>>();
            let mut seen = HashSet::new();
            ensure!(!samples.is_empty(), "joint VCF has no samples");
            for sample in &samples {
                ensure!(
                    !sample.is_empty()
                        && !sample.contains(['/', '\\', '\0'])
                        && seen.insert(sample),
                    "invalid or duplicated sample name {sample:?}"
                );
            }
            return Ok(samples);
        }
    }
    anyhow::bail!("missing #CHROM header in joint VCF {}", path.display())
}

fn candidates<'a>(dir: &'a Path, sample: &'a str) -> impl Iterator<Item = PathBuf> + 'a {
    ["_sv_spa.sort.vcf.gz", "_sv_spa.sort.vcf", ".vcf.gz", ".vcf"]
        .into_iter()
        .map(move |suffix| dir.join(format!("{sample}{suffix}")))
}

fn sample_path(dir: &Path, sample: &str) -> Result<PathBuf> {
    candidates(dir, sample)
        .find(|p| p.is_file())
        .with_context(|| format!("missing VCF for {sample} in {}", dir.display()))
}

/// A header can name inputs that are absent from the command line. A new
/// log at a higher-priority missing path would also shadow a valid file.
pub fn check_merge_log(joint: &Path, dir: &Path) -> Result<()> {
    for sample in sample_order(joint)? {
        for path in candidates(dir, &sample) {
            io::check_log_input(&path)?;
            if path.is_file() {
                break;
            }
        }
    }
    Ok(())
}

/// The legacy merger allows PASS and FILTER dictionary ID 13. Resolve the
/// latter only when it actually names a FILTER in this specific header.
fn filter_13(path: &Path) -> Result<Option<String>> {
    let mut keys = HashSet::from(["PASS".to_string()]);
    for line in io::reader(path)?.lines() {
        let s = line?;
        if !s.starts_with("##") {
            break;
        }
        let Some((kind, header)) = s.split_once("=<ID=") else {
            continue;
        };
        if !matches!(kind, "##INFO" | "##FORMAT" | "##FILTER") {
            continue;
        }
        let key = header.split([',', '>']).next().unwrap();
        let idx = keys.len();
        if keys.insert(key.to_owned()) && idx == 13 && kind == "##FILTER" {
            return Ok(Some(key.to_owned()));
        }
    }
    Ok(None)
}

/// Merge all reference contigs. For a named subset use [Cohort::open].
pub fn merge(reference: &Path, joint: &Path, dir: &Path, out: &mut dyn Write) -> Result<()> {
    Cohort::open(reference, None)?.merge(joint, dir, out)
}

impl Cohort<'_> {
    /// Assign sample IDs in joint header order. Group sites in 30 bp
    /// reference blocks, then compare alleles at the same position.
    /// Preserve sample genotypes and qualities for force calling.
    pub fn merge(mut self, joint: &Path, dir: &Path, out: &mut dyn Write) -> Result<()> {
        let names = sample_order(joint)?;
        // Allocate only occupied 30-bp blocks, instead of 100 million vectors.
        let mut blocks = BTreeMap::<(usize, usize), Vec<Merged>>::new();
        for (id, name) in names.iter().enumerate() {
            let path = sample_path(dir, name)?;
            let exception = filter_13(&path)?;
            let mut new = 0;
            vcf::visit(&path, |r| {
                if r.filter != "PASS" && Some(r.filter) != exception.as_deref() {
                    return Ok(());
                }
                let Some(v) = self.site(r)? else {
                    return Ok(());
                };
                let gt = encode(r.sample(0, "GT").context("missing sample GT")?)?;
                let qual = if r.qual == "." {
                    0
                } else {
                    r.qual.parse::<f32>()? as i16
                };
                let sample = Sample { id, gt, qual };
                let group = blocks.entry((v.tid, v.pos / 30)).or_default();
                let complex = group.len() > 100;
                if let Some(old) = group.iter_mut().find(|s| similar(&s.site, &v, complex)) {
                    old.samples.push(sample);
                } else {
                    group.push(Merged {
                        site: v,
                        samples: vec![sample],
                    });
                    new += 1;
                }
                Ok(())
            })?;
            tracing::info!(id, name, new, "merged sample");
        }
        self.report();
        for mut group in blocks.into_values() {
            group.sort_by_key(|v| (v.site.pos, v.site.len));
            for Merged { site: v, samples } in group {
                write!(
                    out,
                    "{}:{}\t{}\t{}\t{}\tSA:",
                    v.tid, v.pos, v.len, v.reference, v.alt
                )?;
                for s in samples {
                    write!(out, "{}:{}:{}:{}\t", s.id, s.gt[0], s.gt[1], s.qual)?;
                }
                writeln!(out)?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn encoded_phase_and_intermediate() {
        assert_eq!(encode("1|0").unwrap(), [4, 3]);
        assert_eq!(encode("1/1").unwrap(), [4, 4]);
        let v = Site::parse_merged(1, "500\t-2\tACA\tA\tSA:4:4:3:71\t7:4:4:91\t").unwrap();
        assert_eq!((v.tid, v.pos, v.len), (1, 500, -2));
        assert_eq!(Sample::parse("SA:4:4:3:71").unwrap().gt, [4, 3]);
        assert_eq!(Sample::parse("7:4:4:91").unwrap().id, 7);
        for bad in [
            "",
            "4:4:3:71",
            "SA:4:4",
            "SA:4:4:3:71\t7:4:bad:91",
            "SA:1:2:4:40:5",
        ] {
            assert!(Site::parse_merged(1, &format!("500\t-2\tACA\tA\t{bad}")).is_err());
        }
        assert!(encode("0/2").is_err());
    }
}
