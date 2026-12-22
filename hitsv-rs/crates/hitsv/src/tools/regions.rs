//! Haplotype-specific complex regions and PURE_STR to cohort FASTA.
use crate::{io, reference::Reference, vcf::Record};
use anyhow::{Context, Result, ensure};
use std::{
    collections::HashMap,
    fs::File,
    io::{BufRead, BufWriter, Write},
    path::{Path, PathBuf},
};
type Interval = (usize, usize);

/// Any two nearby endpoints with different owners imply an adjacent pair
/// of different owners no farther apart. Mark both owners of such pairs.
fn clustered(sites: &[Interval], distance: usize) -> Vec<bool> {
    let mut points = Vec::with_capacity(sites.len() * 2);
    for (i, &(start, end)) in sites.iter().enumerate() {
        points.extend([(start, i), (end, i)]);
    }
    points.sort_unstable();
    let mut marked = vec![false; sites.len()];
    for w in points.windows(2) {
        let ((a, i), (b, j)) = (w[0], w[1]);
        if i != j && b - a <= distance {
            marked[i] = true;
            marked[j] = true;
        }
    }
    marked
}

fn haplotypes(gt: &str) -> [bool; 2] {
    if let Some((a, b)) = gt.split_once('|') {
        [a == "1", b == "1"]
    } else {
        // An unphased heterozygote cannot assign either haplotype.
        [gt == "1/1"; 2]
    }
}

pub fn csv(path: &Path, distance: usize, min: usize, out: &mut dyn Write) -> Result<()> {
    let mut index = HashMap::<String, usize>::new();
    let mut contigs = Vec::<(String, [Vec<Interval>; 2])>::new();
    for (line_no, line) in io::reader(path)?.lines().enumerate() {
        let line = line?;
        let mut intern = |name: &str| {
            *index.entry(name.to_owned()).or_insert_with(|| {
                contigs.push((name.into(), Default::default()));
                contigs.len() - 1
            })
        };
        if let Some(header) = line.strip_prefix("##contig=<ID=") {
            if let Some(name) = header.split([',', '>']).next() {
                intern(name);
            }
            continue;
        }
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let row =
            Record::parse(&line).with_context(|| format!("{}:{}", path.display(), line_no + 1))?;
        if !matches!(row.filter, "PASS" | ".") || row.alternate.starts_with('*') {
            continue;
        }
        let n = row.length()?.unsigned_abs() as usize;
        if n < min {
            continue;
        }
        let insertion = row.info("SVTYPE") == Some("INS")
            || (row.info("SVTYPE").is_none() && row.alternate.len() > row.reference.len());
        let end = row
            .pos
            .checked_add(if insertion { 1 } else { n })
            .context("SV end overflow")?;
        let active = haplotypes(
            row.sample(0, "GT")
                .context("SV clustering requires GT in the first VCF sample")?,
        );
        let id = intern(row.chrom);
        for (hap, include) in active.into_iter().enumerate() {
            if include {
                contigs[id].1[hap].push((row.pos, end));
            }
        }
    }
    for hap in 0..2 {
        let label = if hap == 0 { "HAP1" } else { "HAP2" };
        for (name, sites) in &contigs {
            let current = &sites[hap];
            for (&(start, end), keep) in current.iter().zip(clustered(current, distance)) {
                if !keep {
                    continue;
                }
                let lo = start.saturating_sub(1);
                let hi = end.checked_add(1).context("region end overflow")?;
                writeln!(out, "{name}\t{lo}\t{hi}\t{label}\tTRUE_POS")?;
                for bin in lo / 500..=hi / 500 {
                    let start = bin * 500;
                    let stop = start.checked_add(500).context("window end overflow")?;
                    writeln!(out, "{name}\t{start}\t{stop}\t{label}\t500W")?;
                }
            }
        }
    }
    Ok(())
}

fn descriptor<'a>(fields: &[&'a str]) -> Result<(&'a str, usize, usize)> {
    let coords = fields[0]
        .strip_prefix("REF_REGION=")
        .context("expected REF_REGION=")?;
    let (name, coords) = coords
        .rsplit_once(':')
        .context("expected chromosome:start-end")?;
    ensure!(
        !name.is_empty() && !name.contains(['/', '\\', '\0']),
        "unsafe reference name"
    );
    let (start, end) = coords.split_once('-').context("expected start-end")?;
    let (start, end) = (start.parse::<usize>()?, end.parse::<usize>()?);
    ensure!(end >= start, "reversed PURE_STR interval");
    if fields.len() == 2 {
        Ok((
            name,
            start.saturating_sub(500),
            end.checked_add(500).context("region end overflow")?,
        ))
    } else {
        Ok((name, start, end))
    }
}

fn sources(list: &Path, preflight: bool) -> Result<Vec<PathBuf>> {
    let mut paths = Vec::new();
    for line in io::reader(list)?.lines() {
        let line = line?;
        let value = line.trim();
        if value.is_empty() || value.starts_with('#') {
            continue;
        }
        let raw = PathBuf::from(value);
        // A new log in the working directory would change which relative
        // input is selected, so guard it even before checking existence.
        if preflight {
            io::check_log_input(&raw)?;
        }
        let path = if raw.is_absolute() || raw.exists() {
            raw
        } else {
            let fallback = list.parent().unwrap_or(Path::new(".")).join(raw);
            if preflight {
                io::check_log_input(&fallback)?;
            }
            fallback
        };
        paths.push(path);
    }
    Ok(paths)
}

/// Reject conflicts with every listed file before opening an append log.
pub fn check_split_log(list: &Path) -> Result<()> {
    sources(list, true)?;
    Ok(())
}

/// Eager publication of thousands of independent files can exhaust file
/// descriptors. Stage each region under one private directory, using a bounded
/// cache of open files across samples.
pub fn split(list: &Path, work: &Path, reference: &Path) -> Result<()> {
    let genome = Reference::open(reference)?;
    std::fs::create_dir_all(work)?;
    let temp = tempfile::tempdir_in(work)?;
    let mut inputs = vec![list.to_owned(), reference.to_owned()];
    let mut seen = std::collections::BTreeSet::new();
    let mut writers = HashMap::<String, BufWriter<File>>::new();
    for path in sources(list, false)? {
        let sample = path
            .parent()
            .and_then(Path::file_name)
            .or_else(|| path.file_stem())
            .and_then(|n| n.to_str())
            .context("missing sample name")?;
        for (i, line) in io::reader(&path)?.lines().enumerate() {
            let line = line?;
            let fields = line.split('\t').collect::<Vec<_>>();
            if fields.len() < 2 {
                continue;
            }
            let (chr, start, end) =
                descriptor(&fields).with_context(|| format!("{}:{}", path.display(), i + 1))?;
            let id = format!("{chr}_{start}_{end}");
            if writers.len() >= 64 && !writers.contains_key(&id) {
                for (_, mut f) in writers.drain() {
                    f.flush()?;
                }
            }
            let write = match writers.entry(id.clone()) {
                std::collections::hash_map::Entry::Occupied(e) => e.into_mut(),
                std::collections::hash_map::Entry::Vacant(e) => {
                    let file = File::options()
                        .create(true)
                        .append(true)
                        .open(temp.path().join(&id))?;
                    e.insert(BufWriter::new(file))
                }
            };
            if seen.insert(id.clone()) {
                // This utility expects faidx-style, inclusive sequence coordinates.
                let sequence = genome.region(&format!("{chr}:{start}-{end}"))?;
                writeln!(write, ">ref{id}")?;
                write.write_all(&sequence)?;
                writeln!(write)?;
            }
            if fields.len() < 5 {
                continue;
            }
            let (_, gt) = fields[2]
                .split_once('=')
                .context("missing PURE_STR genotype")?;
            let ci = gt
                .split(':')
                .nth(4)
                .context("missing contig index")?
                .parse::<usize>()?;
            let seq = fields[4]
                .strip_prefix("CONTIG_STR=")
                .context("missing contig sequence")?;
            writeln!(write, ">{sample}_{id}_{ci}\n{seq}")?;
        }
        inputs.push(path);
    }
    for (_, mut f) in writers {
        f.flush()?;
    }
    let inputs = inputs.iter().map(|p| p.as_path()).collect::<Vec<_>>();
    for id in &seen {
        io::check_output(&work.join(id), &inputs)?;
    }
    for id in seen {
        std::fs::rename(temp.path().join(&id), work.join(id))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn sorted_endpoints_match_pairwise_definition() {
        let mut sites = vec![(0, 5000), (8, 9), (4999, 5001), (42, 42), (42, 42), (0, 2)];
        for i in 0..101 {
            sites.push((i * 37, i * 413 + 1));
        }
        for d in [0, 1, 5, 20, 37, 200, 2000] {
            let expected = sites
                .iter()
                .enumerate()
                .map(|(i, &(a, b))| {
                    sites.iter().enumerate().any(|(j, &(c, e))| {
                        i != j
                            && [a, b]
                                .iter()
                                .any(|&x: &usize| x.abs_diff(c) <= d || x.abs_diff(e) <= d)
                    })
                })
                .collect::<Vec<_>>();
            assert_eq!(clustered(&sites, d), expected);
        }
    }
    #[test]
    fn deletion_length_and_haplotype_are_respected() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let path = temp.path().join("calls.vcf");
        std::fs::write(
            &path,
            concat!(
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n",
                "chrA\t490\t.\tC\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-60\tGT\t1|0\n",
                "chrA\t550\t.\tA\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=55\tGT\t1|1\n",
                "chrA\t551\t.\tA\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=55\tGT\t0/1\n",
                "chrA\t551\t.\tA\t<INS>\t.\tLOW\tSVTYPE=INS;SVLEN=55\tGT\t0|1\n"
            ),
        )?;
        let mut out = vec![];
        csv(&path, 0, 50, &mut out)?;
        assert_eq!(
            String::from_utf8(out)?,
            concat!(
                "chrA\t488\t550\tHAP1\tTRUE_POS\nchrA\t0\t500\tHAP1\t500W\nchrA\t500\t1000\tHAP1\t500W\n",
                "chrA\t548\t551\tHAP1\tTRUE_POS\nchrA\t500\t1000\tHAP1\t500W\n"
            )
        );
        Ok(())
    }
}
