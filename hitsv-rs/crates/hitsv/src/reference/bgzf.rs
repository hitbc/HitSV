//! Positional BGZF reads. Small queries tend to revisit a mate or donor
//! interval. Large chromosome scans should neither evict those hot blocks
//! nor contend with other workers for the cache.
use anyhow::{Context, Result, ensure};
use flate2::read::{GzDecoder, MultiGzDecoder};
use std::{
    fs::File,
    io::{self, BufReader, Read},
    os::unix::fs::FileExt,
    path::Path,
    sync::{Arc, Mutex},
};

const BLOCK_SIZE: usize = 1 << 16;
// At most 1 MiB of decompressed payload per open reference, shared by
// all workers. A collision evicts a single block, without an LRU scan.
const SLOTS: usize = 16;

struct Offset {
    logical: u64,
    file: u64,
}

struct Cached {
    index: usize,
    data: Arc<[u8]>,
}

pub(super) struct BgzfIndex {
    blocks: Vec<Offset>,
    cache: Box<[Mutex<Option<Cached>>]>,
}

impl BgzfIndex {
    pub(super) fn open(path: &Path, file_len: u64) -> Result<Self> {
        let file = File::open(path).context("BGZF reference requires a .gzi index")?;
        let size = file.metadata()?.len();
        let mut input = BufReader::new(file);
        let mut number = || -> io::Result<u64> {
            let mut b = [0; 8];
            input.read_exact(&mut b)?;
            Ok(u64::from_le_bytes(b))
        };
        let count = number()?;
        ensure!(
            size >= 8 && (size - 8) % 16 == 0 && count == (size - 8) / 16,
            "invalid .gzi size"
        );
        // GZI omits the implicit first pair and stores compressed offset first.
        let mut blocks = vec![Offset {
            logical: 0,
            file: 0,
        }];
        for _ in 0..count {
            let next = Offset {
                file: number()?,
                logical: number()?,
            };
            let prev = blocks.last().unwrap();
            ensure!(
                next.file < file_len
                    && next.file > prev.file
                    && next.file - prev.file <= BLOCK_SIZE as u64
                    && next.logical > prev.logical
                    && next.logical - prev.logical <= BLOCK_SIZE as u64,
                "invalid .gzi offset"
            );
            blocks.push(next);
        }
        let cache = (0..SLOTS).map(|_| Mutex::new(None)).collect();
        Ok(Self { blocks, cache })
    }

    /// GZI gives the start but not the size of the last block. Reject
    /// impossible FAI offsets before allocating a chromosome-sized buffer.
    pub(super) fn logical_limit(&self) -> u64 {
        self.blocks
            .last()
            .unwrap()
            .logical
            .saturating_add(BLOCK_SIZE as u64)
    }

    fn block(&self, file: &File, index: usize) -> Result<Arc<[u8]>> {
        let slot = &self.cache[index % SLOTS];
        let lock = || slot.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(hit) = lock().as_ref().filter(|entry| entry.index == index) {
            return Ok(Arc::clone(&hit.data));
        }
        // Never hold a slot lock during I/O or inflation. On simultaneous
        // misses both readers may decode, but they can never share a cursor.
        let start = &self.blocks[index];
        // Reserve one byte past the BGZF bound to detect oversized members
        // without repeatedly growing the buffer during a cache miss.
        let mut raw = Vec::with_capacity(BLOCK_SIZE + 1);
        let input = At {
            file,
            offset: start.file,
        }
        .take(BLOCK_SIZE as u64);
        // A single gzip member is one BGZF block. Read through its trailer
        // to check CRC and length before making the bytes visible to peers.
        GzDecoder::new(input)
            .take(BLOCK_SIZE as u64 + 1)
            .read_to_end(&mut raw)
            .context("decode reference BGZF block")?;
        ensure!(
            !raw.is_empty() && raw.len() <= BLOCK_SIZE,
            "invalid BGZF block size"
        );
        if let Some(next) = self.blocks.get(index + 1) {
            ensure!(
                raw.len() as u64 == next.logical - start.logical,
                "BGZF block disagrees with .gzi"
            );
        }
        let data: Arc<[u8]> = raw.into();
        *lock() = Some(Cached {
            index,
            data: Arc::clone(&data),
        });
        Ok(data)
    }

    pub(super) fn read(&self, file: &File, start: u64, out: &mut [u8]) -> Result<()> {
        let i = self.blocks.partition_point(|b| b.logical <= start) - 1;
        let offset = &self.blocks[i];
        let skip = start - offset.logical;
        ensure!(
            skip < BLOCK_SIZE as u64,
            "query exceeds reference BGZF index"
        );
        let end = start
            .checked_add(out.len() as u64)
            .context("BGZF range overflow")?;
        if out.len() <= BLOCK_SIZE && self.blocks.get(i + 2).is_none_or(|b| end <= b.logical) {
            let block = self.block(file, i)?;
            let tail = block
                .get(skip as usize..)
                .context("stale .gzi block offset")?;
            let n = tail.len().min(out.len());
            out[..n].copy_from_slice(&tail[..n]);
            if n < out.len() {
                ensure!(i + 1 < self.blocks.len(), "truncated BGZF reference");
                let next = self.block(file, i + 1)?;
                let rest = next.get(..out.len() - n).context("short BGZF block")?;
                out[n..].copy_from_slice(rest);
            }
        } else {
            let mut decoder = MultiGzDecoder::new(At {
                file,
                offset: offset.file,
            });
            let skipped = io::copy(&mut decoder.by_ref().take(skip), &mut io::sink())?;
            ensure!(skipped == skip, "truncated BGZF reference");
            decoder.read_exact(out)?;
        }
        Ok(())
    }
}

struct At<'a> {
    file: &'a File,
    offset: u64,
}

impl Read for At<'_> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.file.read_at(buf, self.offset)?;
        self.offset += n as u64;
        Ok(n)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::Reference;
    use std::io::Write;

    #[test]
    fn shared_block_survives_eviction_and_streaming_read() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("ref.fa.gz");
        {
            let mut out = rust_htslib::bgzf::Writer::from_path(&path)?;
            out.write_all(b">chr1\n")?;
            out.write_all(&vec![b'A'; BLOCK_SIZE * (SLOTS + 2)])?;
            out.write_all(b"\n")?;
            out.flush()?;
        }
        let reference = Reference::open(&path)?;
        let index = reference.bgzf.as_ref().unwrap();
        let first = index.block(&reference.file, 0)?;
        reference.fetch("chr1", 100..BLOCK_SIZE * (SLOTS + 1))?;
        assert!(Arc::ptr_eq(&first, &index.block(&reference.file, 0)?));
        index.block(&reference.file, SLOTS)?;
        let reloaded = index.block(&reference.file, 0)?;
        assert!(!Arc::ptr_eq(&first, &reloaded));
        assert_eq!(first, reloaded);
        Ok(())
    }
}
