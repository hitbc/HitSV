//! Profile-guided short-read correction of an assembled long-read contig.
use super::Segment;
use crate::{dna::words, io};
use anyhow::{Context, Result, ensure};
use rustc_hash::FxHashMap;
use std::{collections::BTreeMap, io::BufRead, ops::Range, path::Path};
const K: usize = 13;
const EDGE: usize = 25;

pub struct Profile {
    k: usize,
    reliable: Vec<bool>,
}
impl Profile {
    pub fn load(path: &Path) -> Result<Self> {
        let (mut k, mut skipped, mut canonical) = (0, 0, 0);
        let mut reliable = vec![];
        let mut input = io::reader(path)?;
        let mut row = String::new();
        input.read_line(&mut row).context("k-mer profile header")?;
        loop {
            row.clear();
            if input.read_line(&mut row)? == 0 {
                break;
            }
            let mut fields = row.split_ascii_whitespace();
            let Some(key) = fields.next() else {
                continue;
            };
            let prob = fields
                .next()
                .context("missing k-mer probability")?
                .parse::<f32>()?;
            if k == 0 {
                k = key.len();
                ensure!((1..=K).contains(&k), "k-mer profile requires k in 1..={K}");
                reliable.resize(1 << (2 * k), false);
            }
            ensure!(
                key.len() == k && (0.0..=1.0).contains(&prob),
                "invalid k-mer profile row {key}"
            );
            let mut ascii = [0u8; K];
            for (dest, b) in ascii.iter_mut().zip(key.bytes()) {
                *dest = b.to_ascii_uppercase();
            }
            let Some((_, code)) = words(&ascii[..k], k).next() else {
                ensure!(
                    ascii[..k].iter().all(|b| b"ACGTNRYKMSWBDHV".contains(b)),
                    "invalid base in k-mer profile key {key}"
                );
                skipped += 1;
                continue;
            };
            canonical += 1;
            reliable[code as usize] = prob >= 0.6;
        }
        ensure!(canonical > 0, "no canonical k-mers in profile");
        tracing::info!(k, canonical, skipped, "loaded k-mer profile");
        reliable[0] = false; // Exclude poly-A and poly-T even in a high-confidence profile.
        *reliable.last_mut().unwrap() = false;
        Ok(Self { k, reliable })
    }

    fn regions(&self, bases: &[u8]) -> Vec<Range<usize>> {
        let mut runs: Vec<Range<usize>> = vec![];
        for (i, key) in words(bases, self.k).take_while(|(i, _)| i + K < bases.len()) {
            if self.reliable[key as usize] {
                continue;
            }
            if let Some(r) = runs.last_mut()
                && i == r.end
            {
                r.end += 1;
            } else {
                runs.push(i..i + 1);
            }
        }
        runs
    }

    /// Recheck weak stretches on the assembled haplotype using short-read
    /// anchors outside those stretches. Keep homopolymer length votes
    /// separate from the sequence votes for internal intervals.
    /// If the aligner has masked low-confidence intervals, mirror accepted
    /// edits on the literal sequence to keep both in query coordinates.
    pub fn polish(
        &self,
        bases: &mut Vec<u8>,
        mut literal: Option<&mut Vec<u8>>,
        short: &Segment,
        region: Range<usize>,
    ) {
        let runs = self.regions(bases);
        if runs.is_empty() {
            return;
        }
        let mut index = FxHashMap::<u64, usize>::default();
        let mut j = 0;
        for (i, key) in words(bases, K) {
            while j < runs.len() && runs[j].end + EDGE <= i {
                j += 1;
            }
            if j == runs.len() {
                break;
            }
            if runs[j].start <= i + EDGE {
                index
                    .entry(key)
                    .and_modify(|x| *x = usize::MAX)
                    .or_insert(i);
            }
        }
        let mut observations = vec![BTreeMap::<Vec<u8>, usize>::new(); runs.len()];
        let mut lengths = BTreeMap::<usize, BTreeMap<usize, usize>>::new();
        let homopolymers: Vec<_> = runs_of_bases(bases).filter(|r| r.len() >= 6).collect();
        let mut matches = FxHashMap::<isize, (usize, usize, usize)>::default();
        let mut buffer = Vec::new();
        for r in short.overlap(region).filter(|r| r.mapq >= 20) {
            short.decode(r, &mut buffer);
            let seq = buffer.as_slice();
            matches.clear();
            for (p, key) in words(seq, K) {
                let Some(&t) = index.get(&key) else {
                    continue;
                };
                if t == usize::MAX {
                    continue;
                }
                let entry = matches.entry(t as isize - p as isize).or_insert((0, t, t));
                entry.0 += 1;
                entry.2 = t;
            }
            let Some((&offset, &(n, lo, hi))) = matches
                .iter()
                .max_by_key(|&(d, x)| (x.0, std::cmp::Reverse(*d)))
            else {
                continue;
            };
            if n <= 25 {
                continue;
            }
            let first = runs.partition_point(|s| s.start < lo);
            for (s, obs) in runs[first..].iter().zip(&mut observations[first..]) {
                if s.end > hi {
                    break;
                }
                let start = (s.start as isize - offset) as usize;
                let seq = &seq[start..start + s.len() + K];
                if !seq.contains(&b'N') {
                    if let Some(n) = obs.get_mut(seq) {
                        *n += 1;
                    } else {
                        obs.insert(seq.to_vec(), 1);
                    }
                }
            }
            for q in runs_of_bases(seq).filter(|s| s.len() >= 8 && s.start > 0 && s.end < seq.len())
            {
                let Ok(pos) = usize::try_from(q.start as isize + offset) else {
                    continue;
                };
                let first = homopolymers.partition_point(|h| h.start + 10 < pos);
                if let Some(h) = homopolymers[first..]
                    .iter()
                    .take_while(|h| h.start <= pos + 10)
                    .filter(|h| bases[h.start] == seq[q.start])
                    .min_by_key(|h| h.start.abs_diff(pos))
                {
                    *lengths
                        .entry(h.start)
                        .or_default()
                        .entry(q.len())
                        .or_default() += 1;
                }
            }
        }
        for (s, obs) in runs.into_iter().zip(observations) {
            if let Some(new) = consensus(&obs, false) {
                let old = &mut bases[s.start..s.end + K];
                let errors = old.iter().zip(new).filter(|(a, b)| a != b).count();
                if (1..=2).contains(&errors) && !old.contains(&b'N') {
                    old.copy_from_slice(new);
                    if let Some(seq) = literal.as_deref_mut() {
                        seq[s.start..s.end + K].copy_from_slice(new);
                    }
                }
            }
        }
        // Edit right-to-left to keep all contig offsets valid.
        for r in homopolymers.into_iter().rev() {
            let Some(&size) = lengths.get(&r.start).and_then(|obs| consensus(obs, true)) else {
                continue;
            };
            let base = bases[r.start];
            if base != b'N' && size != r.len() && bases[r.clone()].iter().all(|&a| a == base) {
                if let Some(seq) = literal.as_deref_mut() {
                    seq.splice(r.clone(), std::iter::repeat_n(base, size));
                }
                bases.splice(r, std::iter::repeat_n(base, size));
            }
        }
    }
}

fn runs_of_bases(seq: &[u8]) -> impl Iterator<Item = Range<usize>> + '_ {
    let mut start = 0;
    std::iter::from_fn(move || {
        if start == seq.len() {
            return None;
        }
        let lo = start;
        while start < seq.len() && seq[lo] == seq[start] {
            start += 1;
        }
        Some(lo..start)
    })
}

fn consensus<T>(counts: &BTreeMap<T, usize>, strict: bool) -> Option<&T> {
    let total: usize = counts.values().sum(); // Strict requires >70%, otherwise >=70%.
    counts.iter().find_map(|(base, &n)| {
        (n >= 3 && n * 10 >= 7 * total + usize::from(strict)).then_some(base)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn ambiguity_is_not_a_concrete_index() -> Result<()> {
        use std::io::Write;
        let mut f = tempfile::NamedTempFile::new()?;
        f.write_all(b"kmer\tprob\nACTCAATGA\t0.85\nACTCRATGA\t0.0\nTYCATTGCA\t0.0\n")?;
        let profile = Profile::load(f.path())?;
        assert_eq!(profile.reliable.iter().filter(|&&x| x).count(), 1);
        f.write_all(b"AAAAAAAA!\t0.9\n")?;
        assert!(Profile::load(f.path()).is_err());
        Ok(())
    }
    #[test]
    fn minimum_and_ratio() {
        let x = BTreeMap::from([(9, 7), (10, 3)]);
        assert_eq!(consensus(&x, false), Some(&9));
        assert_eq!(consensus(&x, true), None);
        assert_eq!(consensus(&BTreeMap::from([(8, 2)]), false), None);
        assert_eq!(
            runs_of_bases(b"ACCCG").collect::<Vec<_>>(),
            vec![0..1, 1..4, 4..5]
        );
    }
}
