//! RepeatMasker .out and TRF -ngs for a single region. The legacy logs
//! preserve the original RepeatMasker numbers, and expand TRF by 10 bases.
use crate::{alignment::Path as AlignmentPath, io};
use anyhow::{Context, Result, ensure};
use std::{collections::HashMap, io::BufRead, ops::Range, path::Path};

pub(super) struct Repeat {
    pub interval: Range<usize>,
    pub family: String,
    pub summary: String,
}
impl Repeat {
    fn simple(&self) -> bool {
        self.family.contains("Simple_repeat") || self.family.contains("Satellite")
    }
    pub(super) fn mobile(&self) -> bool {
        ["SINE", "LINE", "Retroposon", "DNA", "RC", "LTR"]
            .iter()
            .any(|tag| self.family.contains(tag))
    }
}

pub(super) struct Tandem {
    pub interval: Range<usize>,
    pub period: f32,
    pub copies: f32,
    pub motif_size: f32,
    pub summary: String,
}

#[derive(Default)]
pub(super) struct Contig {
    pub name: String,
    pub seq: String,
    pub rm: Vec<Repeat>,
    pub trf: Vec<Tandem>,
    pub repeated: Vec<bool>,
    pub regions: Vec<Range<usize>>,
    pub mapping: Option<AlignmentPath>,
    pub hom: bool,
}
pub(super) fn overlap(a: &Range<usize>, b: &Range<usize>) -> usize {
    a.end.min(b.end).saturating_sub(a.start.max(b.start))
}

impl Contig {
    fn mask(&mut self) {
        let n = self.seq.len();
        self.repeated = vec![false; n];
        for iv in self
            .trf
            .iter()
            .map(|r| &r.interval)
            .chain(self.rm.iter().filter(|r| r.simple()).map(|r| &r.interval))
        {
            self.repeated[iv.start.min(n)..iv.end.min(n)].fill(true);
        }
        let mut lo = 0;
        for i in 1..n {
            if self.repeated[i] != self.repeated[lo] {
                self.regions.push(lo..i);
                lo = i;
            }
        }
        self.regions.push(lo..n);
    }

    pub fn repeat_length(&self, interval: &Range<usize>) -> usize {
        let mut repeated = self.repeated[interval.clone()].to_vec();
        for rm in self
            .rm
            .iter()
            .filter(|r| r.mobile() && !r.simple() && overlap(interval, &r.interval) > 0)
        {
            let simple = self
                .trf
                .iter()
                .filter(|r| r.motif_size < 6.)
                .map(|r| overlap(&rm.interval, &r.interval))
                .sum::<usize>();
            if simple * 5 < 4 * rm.interval.len() {
                let lo = rm.interval.start.max(interval.start) - interval.start;
                let hi = rm.interval.end.min(interval.end) - interval.start;
                repeated[lo..hi].fill(false);
            }
        }
        repeated.into_iter().filter(|&b| b).count()
    }

    pub fn sample(&self) -> &str {
        self.name.split_once("_chr").map_or(&self.name, |x| x.0)
    }
}

/// Associate RepeatMasker and TRF intervals with the contig FASTA
/// before any pairwise comparison. Contig identifiers, sample IDs and
/// the reference entry all come from the same ordered input.
pub fn load(fasta: &Path, repeat_masker: &Path, trf: &Path) -> Result<Vec<Contig>> {
    let mut contigs = Vec::<Contig>::new();
    let mut names = HashMap::new();
    let mut samples = HashMap::<String, usize>::new();
    for line in io::reader(fasta)?.lines() {
        let line = line?;
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(title) = line.strip_prefix('>') {
            let name = title
                .split_whitespace()
                .next()
                .context("empty contig name")?
                .to_string();
            ensure!(
                names.insert(name.clone(), contigs.len()).is_none(),
                "duplicate contig {name}"
            );
            let c = Contig {
                name,
                ..Default::default()
            };
            *samples.entry(c.sample().to_owned()).or_default() += 1;
            contigs.push(c);
        } else {
            ensure!(
                line.bytes().all(|b| b.is_ascii_alphabetic()),
                "invalid contig sequence"
            );
            contigs
                .last_mut()
                .context("expected FASTA header")?
                .seq
                .push_str(line);
        }
    }
    ensure!(
        contigs.first().is_some_and(|c| c.name.contains("ref")),
        "first contig must be the reference"
    );
    for c in &mut contigs {
        ensure!(!c.seq.is_empty(), "empty contig {}", c.name);
        c.seq.make_ascii_uppercase();
        c.hom = samples[c.sample()] == 1;
    }
    for (line_no, line) in io::reader(repeat_masker)?.lines().enumerate() {
        let line = line?;
        let f = line.split_whitespace().collect::<Vec<_>>();
        if f.first().is_none_or(|x| x.parse::<i32>().is_err()) {
            continue;
        }
        ensure!(f.len() >= 15, "invalid RepeatMasker row {}", line_no + 1);
        let Some(&id) = names.get(f[4]) else {
            continue;
        };
        let start = f[5].parse::<usize>()?;
        let end = f[6].parse::<usize>()?;
        ensure!(
            start <= end && end <= contigs[id].seq.len(),
            "invalid RepeatMasker interval at line {}",
            line_no + 1
        );
        let summary = format!(
            "{} P_query: [{start}-{end}, len {}] mode {} REP:[{} {}] perc_div {}",
            f[4],
            end - start,
            f[8],
            f[9],
            f[10],
            f[1].parse::<f32>()?
        );
        contigs[id].rm.push(Repeat {
            interval: start..end,
            family: f[10].into(),
            summary,
        });
    }
    let mut current = None;
    for (line_no, line) in io::reader(trf)?.lines().enumerate() {
        let line = line?;
        let line = line.trim();
        if let Some(name) = line
            .strip_prefix('@')
            .or_else(|| line.strip_prefix("Sequence:"))
        {
            current = names
                .get(
                    name.split_whitespace()
                        .next()
                        .context("empty TRF sequence name")?,
                )
                .copied();
            continue;
        }
        let Some(id) = current else {
            continue;
        };
        let f = line.split_whitespace().collect::<Vec<_>>();
        if f.first().is_none_or(|x| x.parse::<usize>().is_err()) {
            continue;
        }
        ensure!(f.len() >= 15, "invalid TRF row {}", line_no + 1);
        let start = f[0].parse::<usize>()?;
        let end = f[1].parse::<usize>()?;
        ensure!(
            start > 0 && end >= start && end <= contigs[id].seq.len(),
            "invalid TRF interval at line {}",
            line_no + 1
        );
        if end - start < 30 {
            continue;
        }
        let lo = start.saturating_sub(11);
        let hi = end + 9;
        let summary = format!(
            "{} R_region: [{lo}-{hi}, len {}] percMatches {}, motifSeq {} trSeq {}",
            contigs[id].name,
            hi - lo,
            f[5].parse::<f32>()?,
            f[13],
            f[14]
        );
        contigs[id].trf.push(Tandem {
            interval: lo..hi,
            period: f[2].parse()?,
            copies: f[3].parse()?,
            motif_size: f[4].parse()?,
            summary,
        });
    }
    for c in &mut contigs {
        c.mask();
    }
    Ok(contigs)
}
