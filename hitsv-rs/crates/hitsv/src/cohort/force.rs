//! Genotype supplied sites against short reads. Each cluster compares the
//! reference and the requested alternate haplotypes against the same reads.
mod diploid;
mod haplotype;
use super::{Cohort, Site};
use crate::{alignment::Aligner, io, repeats::Index};
use anyhow::{Context, Result, ensure};
use haplotype::{Haplotype, Scorer};
use rust_htslib::bam::{self, Read};
use std::{io::Write, path::Path};

/// Upstream force calling compares at most 19 alternatives plus REF.
const MAX_ALTERNATES: usize = 19;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Evidence {
    reference: usize,
    alternate: usize,
    other: usize,
}
impl Evidence {
    fn genotype(self) -> &'static str {
        let (a, r) = (self.alternate, self.reference);
        if a.max(r) < 4 || (a + r) * 3 < self.other {
            "./."
        } else if a > 4 * r {
            "1/1"
        } else if a * 3 < r {
            "0/0"
        } else {
            "0/1"
        }
    }
}

fn pairs(bam: &mut bam::IndexedReader, tid: u32, site: &Site) -> Result<Evidence> {
    let p = site.pos as i64 + 1;
    let q = p + (-site.len).max(0);
    bam.fetch((tid, (p - 1000).max(0), p + 150))?;
    let mut ev = Evidence::default();
    let mut r = bam::Record::new();
    while let Some(next) = bam.read(&mut r) {
        next?;
        if !io::primary(&r)
            || r.mapq() < 10
            || r.is_unmapped()
            || r.mtid() < 0
            || r.insert_size() < 0
        {
            continue;
        }
        let end = r.pos() + r.seq_len() as i64;
        if !(p - 850..=p).contains(&end) {
            continue;
        }
        let remote = r.insert_size() == 0 || r.insert_size() > 1_000_000;
        if site.len > 0 && remote {
            ev.alternate += 1;
            continue;
        }
        if remote || r.mtid() != tid as i32 {
            continue;
        }
        let m = r.mpos();
        let a = site.len < 0 && (q..=q + 700).contains(&m);
        let b = (p..=p + 700).contains(&m);
        match (a, b) {
            (true, false) => ev.alternate += 1,
            (false, true) => ev.reference += 1,
            (true, true) => ev.other += 1,
            _ => {}
        }
    }
    Ok(ev)
}

/// Force-call all reference contigs. For a named subset use [Cohort::open].
pub fn force(
    reference: &Path,
    input: &Path,
    reads: &Path,
    repeat: &Path,
    sample: usize,
    budget: usize,
    out: &mut dyn Write,
) -> Result<()> {
    Cohort::open(reference, None)?.force(input, reads, repeat, sample, budget, out)
}

impl Cohort<'_> {
    /// Re-genotype all supplied sites from this BAM. The sample ID labels
    /// the output. Existing cohort genotypes are validated but do not vote
    /// in local haplotype or distant-pair scoring.
    pub fn force(
        mut self,
        input: &Path,
        reads: &Path,
        repeat: &Path,
        sample: usize,
        budget: usize,
        out: &mut dyn Write,
    ) -> Result<()> {
        let repeats = Index::open(repeat)?;
        let mut bam = io::indexed(reads, self.path)?;
        let mut a = Aligner::new(budget)?;
        let mut variants = self.sites(input)?;
        let genome = &self.genome;
        // Resolve each required BAM target once, before writing the VCF header.
        // A subset BAM is sufficient and its dictionary may be in a different order.
        // Sites are sorted by FASTA ID. Walk the dictionary forwards once
        // and keep only contigs with sites, including on fragmented assemblies.
        let mut dict = genome.sequences().enumerate();
        let mut targets = Vec::new();
        for sites in variants.chunk_by_mut(|a, b| a.tid == b.tid) {
            let tid = sites[0].tid;
            let (_, (chrom, length)) = dict
                .find(|&(id, _)| id == tid)
                .context("unknown or out-of-order cohort contig ID")?;
            let bam_tid = bam
                .header()
                .tid(chrom.as_bytes())
                .with_context(|| format!("missing BAM chromosome {chrom}"))?;
            targets.push((tid, chrom, length, bam_tid, sites));
        }
        let mut quality = 0.;
        let mut count = 0u64;
        crate::vcf::forced_header(genome, sample, out)?;
        for (tid, chrom, length, bam_tid, sites) in targets {
            let mut start = 0;
            while start < sites.len() {
                let mut stop = start + 1;
                while stop < sites.len()
                    && sites[stop].pos - sites[stop - 1].pos < 30
                    && stop - start < MAX_ALTERNATES
                {
                    stop += 1;
                }
                let group = &mut sites[start..stop];
                let mut which = vec![];
                let mut evidence = vec![("UNRESOLVED", Evidence::default()); group.len()];
                for (i, v) in group.iter_mut().enumerate() {
                    ensure!(
                        v.pos < length && v.len.unsigned_abs() <= i32::MAX as u64,
                        "invalid merged site at {chrom}:{}",
                        v.pos + 1
                    );
                    if v.alt == "<DEL>" && (-700..0).contains(&v.len) {
                        let end = v.pos + 1 + v.len.unsigned_abs() as usize;
                        v.reference = String::from_utf8(genome.fetch(chrom, v.pos..end)?)?;
                        v.alt = v.reference[..1].to_string();
                    }
                    if v.len > 800 || v.len < -700 {
                        evidence[i] = ("DR", pairs(&mut bam, bam_tid, v)?);
                    } else if !v.alt.starts_with('<')
                        && v.reference.len().max(v.alt.len()) <= 50_000
                    {
                        which.push(i);
                    }
                }
                if !which.is_empty() {
                    let lo = group[0].pos.saturating_sub(300);
                    let hi = which
                        .iter()
                        .map(|&idx| group[idx].pos + group[idx].reference.len())
                        .max()
                        .unwrap();
                    ensure!(hi <= length, "site extends beyond chromosome end");
                    let hi = (hi + 300).min(length);
                    let mut ref_bases = genome.fetch(chrom, lo..hi)?;
                    ref_bases.make_ascii_uppercase();
                    let haps = which
                        .iter()
                        .map(|&i| Haplotype::new(&group[i], lo, &ref_bases))
                        .collect::<Result<Vec<_>>>()?;
                    let mut scorer = Scorer::new(haps.len());
                    bam.fetch((bam_tid, lo as i64, hi as i64))?;
                    let mut r = bam::Record::new();
                    while let Some(next) = bam.read(&mut r) {
                        next?;
                        if !io::primary(&r) || r.is_unmapped() || r.mapq() < 10 || r.seq_len() == 0
                        {
                            continue;
                        }
                        let q = r.qual().iter().map(|&v| v as u64).sum::<u64>() as f64;
                        count += 1;
                        quality += q;
                        if count > 100 && q * (count as f64) < quality * 0.8 {
                            continue;
                        }
                        scorer.add(&r, lo, &ref_bases, &haps, &mut a)?;
                    }
                    let (pair, votes) = scorer.competition.select();
                    for (&i, support) in which.iter().zip(votes) {
                        evidence[i] = ("HAP", support);
                    }
                    tracing::debug!(
                        chrom,
                        lo,
                        hi,
                        ?pair,
                        reads = scorer.competition.reads,
                        "force-called cluster"
                    );
                }
                for (v, (method, ev)) in group.iter().zip(evidence) {
                    let gt = ev.genotype();
                    let filter = if gt == "./." { "NoCall" } else { "PASS" };
                    let kind = match v.len.cmp(&0) {
                        std::cmp::Ordering::Greater => "INS",
                        std::cmp::Ordering::Less => "DEL",
                        _ => "INDEL",
                    };
                    let repeat = repeats
                        .search(tid, v.pos.saturating_sub(repeats.window), v.pos)
                        .iter()
                        .any(|r| r.start <= v.pos && v.pos - r.start < repeats.window);
                    let flag = if repeat { ";VNTR" } else { "" };
                    writeln!(
                        out,
                        "{chrom}\t{}\t.\t{}\t{}\t.\t{filter}\tSVTYPE={kind};SVLEN={};METHOD={method}{flag}\tGT:SR\t{gt}:{},{},{}",
                        v.pos + 1,
                        v.reference,
                        v.alt,
                        v.len,
                        ev.reference,
                        ev.alternate,
                        ev.other
                    )?;
                }
                start = stop;
            }
        }
        tracing::info!(sites = variants.len(), sample, "finished forced genotyping");
        Ok(())
    }
}
