//! Concurrent FASTA queries by .fai byte offsets. BGZF offsets come from .gzi.
//! No worker mutates a shared file cursor or takes ownership of C-allocated bases.
use anyhow::{Context, Result, bail, ensure};
mod bgzf;
use bgzf::BgzfIndex;
use std::{
    collections::HashMap,
    fs::File,
    io::{BufRead, BufReader},
    ops::Range,
    os::unix::fs::FileExt,
    path::{Path, PathBuf},
};

pub struct Reference {
    file: File,
    entries: Vec<Entry>,
    names: HashMap<String, usize>,
    bgzf: Option<BgzfIndex>,
}

struct Entry {
    name: String,
    length: usize,
    offset: u64,
    bases: u64,
    stride: u64,
}

impl Entry {
    fn byte(&self, pos: usize) -> Result<u64> {
        let p = pos as u64;
        (p / self.bases)
            .checked_mul(self.stride)
            .and_then(|n| n.checked_add(p % self.bases))
            .and_then(|n| n.checked_add(self.offset))
            .context("FAI byte offset overflow")
    }

    /// Bytes within a single FASTA line already form a contiguous sequence.
    /// For longer queries, leave the first (possibly partial) line in place
    /// and compact the rest in the original allocation. `byte` excludes the
    /// final terminator, even when the interval ends at a row boundary.
    fn strip_newlines(&self, start: usize, out: &mut Vec<u8>) -> Result<()> {
        let width = usize::try_from(self.bases)?;
        let gap = (self.stride - self.bases) as usize;
        let mut read = width - start % width;
        let mut written = read;
        while read < out.len() {
            let tail = &out[read..];
            ensure!(
                match gap {
                    1 => matches!(tail[0], b'\n' | b'\r'),
                    2 => tail.starts_with(b"\r\n"),
                    _ => false,
                },
                "unexpected FASTA line ending or stale index for {}",
                self.name
            );
            read += gap;
            let n = width.min(out.len() - read);
            out.copy_within(read..read + n, written);
            read += n;
            written += n;
        }
        out.truncate(written);
        Ok(())
    }
}

fn suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut name = path.as_os_str().to_owned();
    name.push(suffix);
    name.into()
}

impl Reference {
    pub fn open(path: &Path) -> Result<Self> {
        Self::load(path).with_context(|| format!("open reference {}", path.display()))
    }

    /// Build a missing FASTA index and validate entry dimensions before
    /// any worker computes offsets. Compressed files need a second map
    /// from logical FASTA bytes to BGZF blocks.
    fn load(path: &Path) -> Result<Self> {
        let file = File::open(path)?;
        let index = suffix(path, ".fai");
        let mut magic = [0u8; 2];
        file.read_exact_at(&mut magic, 0)?;
        let compressed = magic == [31, 139];
        if !index.try_exists()? {
            tracing::info!(reference=%path.display(),"building FASTA index");
            rust_htslib::faidx::build(path)
                .map_err(|e| anyhow::anyhow!("build FASTA index: {e}"))?;
        }
        let mut entries = Vec::new();
        let mut names = HashMap::new();
        let bytes = file.metadata()?.len();
        let bgzf = compressed
            .then(|| BgzfIndex::open(&suffix(path, ".gzi"), bytes))
            .transpose()?;
        let limit = bgzf.as_ref().map_or(bytes, BgzfIndex::logical_limit);
        for (row, line) in BufReader::new(File::open(&index)?).lines().enumerate() {
            let line = line?;
            let fields: Vec<_> = line.split('\t').collect();
            ensure!(
                fields.len() >= 5 && !fields[0].is_empty(),
                "invalid FAI line {}",
                row + 1
            );
            let e = Entry {
                name: fields[0].into(),
                length: fields[1].parse()?,
                offset: fields[2].parse()?,
                bases: fields[3].parse()?,
                stride: fields[4].parse()?,
            };
            ensure!(
                e.length > 0 && e.bases > 0 && e.stride >= e.bases && e.stride - e.bases <= 2,
                "invalid FASTA line geometry for {}",
                e.name
            );
            ensure!(
                e.byte(e.length - 1)? < limit,
                "FASTA shorter than .fai for {}",
                e.name
            );
            ensure!(
                names.insert(e.name.clone(), entries.len()).is_none(),
                "duplicate sequence {}",
                e.name
            );
            entries.push(e);
        }
        ensure!(!entries.is_empty(), "empty FASTA index");
        Ok(Self {
            file,
            entries,
            names,
            bgzf,
        })
    }

    pub fn sequences(&self) -> impl ExactSizeIterator<Item = (&str, usize)> {
        self.entries.iter().map(|e| (e.name.as_str(), e.length))
    }

    pub fn id(&self, name: &str) -> Result<usize> {
        self.names
            .get(name)
            .copied()
            .with_context(|| format!("missing reference sequence '{name}'"))
    }

    /// Map an optional case-sensitive name list to the original FASTA IDs.
    /// The absence of a mask means all contigs, including scaffolds and decoys.
    pub(crate) fn selection(&self, list: Option<&Path>) -> Result<Option<Vec<bool>>> {
        let Some(path) = list else { return Ok(None) };
        let mut mask = vec![false; self.sequences().len()];
        for (i, line) in crate::io::reader(path)?.lines().enumerate() {
            let line = line?;
            let name = line.trim();
            if !name.is_empty() {
                let tid = self
                    .id(name)
                    .with_context(|| format!("--contig-list {}:{}", path.display(), i + 1))?;
                mask[tid] = true;
            }
        }
        ensure!(
            mask.contains(&true),
            "empty --contig-list {}",
            path.display()
        );
        Ok(Some(mask))
    }

    pub fn len_of(&self, name: &str) -> Result<usize> {
        Ok(self.entries[self.id(name)?].length)
    }

    pub fn fetch(&self, name: &str, range: Range<usize>) -> Result<Vec<u8>> {
        let entry = &self.entries[self.id(name)?];
        ensure!(
            range.start <= range.end && range.end <= entry.length,
            "reference interval {name}:{}..{} exceeds length {}",
            range.start,
            range.end,
            entry.length
        );
        if range.is_empty() {
            return Ok(Vec::new());
        }
        let start = entry.byte(range.start)?;
        let bytes = entry.byte(range.end - 1)? - start + 1;
        let mut out = vec![0u8; usize::try_from(bytes)?];
        if let Some(index) = &self.bgzf {
            index.read(&self.file, start, &mut out)?;
        } else {
            self.file.read_exact_at(&mut out, start)?;
        }
        if out.len() != range.len() {
            entry.strip_newlines(range.start, &mut out)?;
        }
        ensure!(
            out.len() == range.len() && out.iter().all(|b| b.is_ascii_alphabetic() || *b == b'*'),
            "malformed FASTA or stale index for {name}:{}..{}",
            range.start,
            range.end
        );
        Ok(out)
    }

    /// faidx region strings use one-based, inclusive endpoints.
    pub fn region(&self, region: &str) -> Result<Vec<u8>> {
        if let Ok(n) = self.len_of(region) {
            return self.fetch(region, 0..n);
        }
        let Some((name, coords)) = region.rsplit_once(':') else {
            bail!("unknown reference name {region}")
        };
        let n = self.len_of(name)?;
        let coords = coords.replace(',', "");
        let (start, end) = coords.split_once('-').unwrap_or((&coords, ""));
        let lo = if start.is_empty() {
            1
        } else {
            start.parse::<usize>()?
        };
        let hi = if end.is_empty() {
            n
        } else {
            end.parse::<usize>()?.min(n)
        };
        ensure!(lo <= hi, "empty or reversed reference interval {region}");
        self.fetch(name, lo.saturating_sub(1)..hi)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn indexed_coordinates_and_crlf() -> Result<()> {
        let d = tempfile::tempdir()?;
        let path = d.path().join("ref.fa");
        std::fs::write(&path, b">chr1\r\nACGT\r\nTaCA\r\nGG\r\n>chr2\r\nC\r\n")?;
        let r = Reference::open(&path)?;
        assert_eq!(r.region("chr1:4-6")?, b"TTa");
        assert_eq!(r.fetch("chr1", 0..10)?, b"ACGTTaCAGG");
        assert_eq!(r.region("chr2")?, b"C");
        assert!(r.fetch("chr1", 0..11).is_err());
        assert!(r.region("chr1:8-1").is_err());
        assert!(r.region("absent").is_err());
        Ok(())
    }
}
