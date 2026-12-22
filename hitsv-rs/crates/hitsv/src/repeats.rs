//! HitSV local-repeat index (600 bp windows, stride 300, k=20..180).
use crate::{io, reference::Reference};
use anyhow::{Context, Result, ensure};
use std::{
    collections::HashMap,
    io::{BufRead, Write},
    path::Path,
};

const WINDOW: usize = 600;
const STEP: usize = 300;
const K: usize = 20;
const MAX: usize = 180;
const BUCKETS: usize = 1024;

/// Bucket 20-mer seeds without allocating substrings. Each longer repeat
/// necessarily shares a seed. Verify collisions by comparing the actual bases.
struct Seeds {
    heads: [u16; BUCKETS],
    links: [u16; WINDOW],
}

impl Seeds {
    fn level(&mut self, seq: &[u8]) -> usize {
        if seq.len() < MAX {
            return 0;
        }
        self.heads.fill(0);
        let (mut key, mut clean, mut best) = (0u64, 0usize, 0usize);
        for (i, &base) in seq.iter().enumerate() {
            if base == b'N' {
                clean = 0;
                continue;
            }
            clean += 1;
            key = ((key << 2) | ((base as u64 >> 1) & 3)) & ((1u64 << (2 * K)) - 1);
            if clean < K {
                continue;
            }
            let pos = i + 1 - K;
            let slot = (key.wrapping_mul(0x9e3779b97f4a7c15) >> (64 - BUCKETS.ilog2())) as usize;
            let mut prev = self.heads[slot];
            self.heads[slot] = (pos + 1) as u16; // Zero terminates each collision chain.
            self.links[pos] = prev;
            if pos + best + K > seq.len() {
                break;
            }
            while prev != 0 {
                let j = prev as usize - 1;
                prev = self.links[j];
                let mut n = best + K; // Only a full extra 20 bp can raise the repeat level.
                if seq[pos..pos + n] != seq[j..j + n]
                    || (n > K && seq[pos + K..pos + n].contains(&b'N'))
                {
                    continue;
                }
                while n < MAX && pos + n + K <= seq.len() {
                    let a = &seq[pos + n..pos + n + K];
                    if a.contains(&b'N') || a != &seq[j + n..j + n + K] {
                        break;
                    }
                    n += K;
                }
                best = n;
                if n == MAX {
                    return n;
                }
                if pos + best + K > seq.len() {
                    return best;
                }
            }
        }
        best
    }
}

pub fn build(reference: &Reference, bed: bool, out: &mut dyn Write) -> Result<()> {
    if !bed {
        writeln!(out, "{WINDOW}\t{STEP}\t0")?
    }
    let mut seeds = Seeds {
        heads: [0; BUCKETS],
        links: [0; WINDOW],
    };
    const CHUNK: usize = STEP * 16384;
    for (tid, (name, length)) in reference.sequences().enumerate() {
        for start in (0..length).step_by(CHUNK) {
            let limit = (start + CHUNK).min(length);
            let seq = reference.fetch(name, start..(limit + WINDOW - STEP).min(length))?;
            for pos in (start..limit).step_by(STEP) {
                let end = (pos + WINDOW).min(length);
                let level = seeds.level(&seq[pos - start..end - start]);
                if level > 0 {
                    if bed {
                        writeln!(out, "{name}\t{pos}\t{end}\t{level}")?
                    } else {
                        writeln!(out, "{tid}\t{pos}\t{level}")?
                    }
                }
            }
        }
    }
    Ok(())
}

#[derive(Clone, Copy, Debug)]
pub struct Repeat {
    pub start: usize,
    pub level: usize,
}

#[derive(Debug)]
pub struct Index {
    pub window: usize,
    step: usize,
    hits: HashMap<usize, Vec<Repeat>>,
}

impl Index {
    pub fn open(path: &Path) -> Result<Self> {
        Self::read(io::reader(path)?)
            .with_context(|| format!("read repeat index {}", path.display()))
    }
    fn read(input: impl BufRead) -> Result<Self> {
        let mut lines = input.lines();
        let [window, step, _] = fields(&lines.next().context("empty repeat index")??)?;
        ensure!(window > 0 && step > 0, "zero repeat window or step");
        let mut hits: HashMap<usize, Vec<Repeat>> = HashMap::new();
        for (i, line) in lines.enumerate() {
            let line = line?;
            if line.trim().is_empty() {
                continue;
            }
            let [tid, start, level] = fields(&line).with_context(|| format!("line {}", i + 2))?;
            ensure!(
                start.checked_add(window).is_some(),
                "repeat window end overflow on line {}",
                i + 2
            );
            if level >= 40 {
                hits.entry(tid).or_default().push(Repeat { start, level });
            }
        }
        for v in hits.values_mut() {
            v.sort_unstable_by_key(|r| r.start);
        }
        Ok(Self { window, step, hits })
    }

    /// Preserve RefLocalRepeat::search's aligned bounds including its extra step.
    pub fn search(&self, tid: usize, lo: usize, hi: usize) -> &[Repeat] {
        let Some(v) = self.hits.get(&tid) else {
            return &[];
        };
        if lo > hi {
            return &[];
        }
        let min = lo - lo % self.step;
        let max = (hi - hi % self.step).saturating_add(self.step);
        &v[v.partition_point(|r| r.start < min)..v.partition_point(|r| r.start <= max)]
    }
}

fn fields(line: &str) -> Result<[usize; 3]> {
    let mut parts = line.split_ascii_whitespace();
    let mut values = [0; 3];
    for v in &mut values {
        *v = parts.next().context("expected three columns")?.parse()?
    }
    ensure!(parts.next().is_none(), "unexpected repeat columns");
    Ok(values)
}

#[cfg(test)]
mod tests {
    #[test]
    fn overflowing_repeat_endpoint_is_rejected() {
        let data = format!("600\t300\t0\n0\t{}\t60\n", usize::MAX);
        assert!(super::Index::read(data.as_bytes()).is_err());
    }

    use super::*;
    use std::collections::HashSet;
    fn naive(seq: &[u8]) -> usize {
        if seq.len() < MAX {
            return 0;
        }
        (K..MAX + 1)
            .step_by(K)
            .rev()
            .find(|&k| {
                let mut set = HashSet::new();
                seq.windows(k).any(|s| !s.contains(&b'N') && !set.insert(s))
            })
            .unwrap_or(0)
    }
    #[test]
    fn matches_exhaustive_kmers() {
        let mut seeds = Seeds {
            heads: [0; BUCKETS],
            links: [0; WINDOW],
        };
        let mut rng = crate::dna::Generator(24);
        for n in [10, 179, 180, 320, 599, 600] {
            let mut s: Vec<u8> = (0..n)
                .map(|_| b"ACGT"[(rng.advance() % 4) as usize])
                .collect();
            for len in [0, 20, 21, 39, 40, 80, 180] {
                if 2 * len > n {
                    continue;
                }
                s.copy_within(0..len, n - len);
                assert_eq!(seeds.level(&s), naive(&s));
                s[n - 1] = b'N';
                assert_eq!(seeds.level(&s), naive(&s));
            }
        }
        assert_eq!(seeds.level(&[b'N'; 600]), 0);
        assert_eq!(seeds.level(&[b'A'; 600]), 180);
    }
    #[test]
    fn aligned_query() -> Result<()> {
        let idx = Index::read(&b"600\t300\t0\n0\t0\t20\n0\t600\t40\n0\t900\t100\n"[..])?;
        assert!(idx.search(0, 0, 299).is_empty());
        assert_eq!(idx.search(0, 300, 320)[0].level, 40);
        assert_eq!(idx.search(0, 600, 620).len(), 2);
        Ok(())
    }
}
