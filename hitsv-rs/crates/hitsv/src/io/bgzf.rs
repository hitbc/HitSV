//! HTSlib handles compression. The outer temporary file controls publication.
use super::{buffered, publish};
use anyhow::{Context, Result, ensure};
use rust_htslib::bgzf::Writer;
use std::{io::Write, os::unix::fs::FileExt, path::Path};

// The canonical 28-byte empty member emitted by bgzf_close.
const EOF: [u8; 28] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

pub(crate) fn bgzf_output(
    path: &Path,
    write: impl FnOnce(&mut dyn Write) -> Result<()>,
) -> Result<()> {
    publish(path, |tmp| {
        // Writer closes on Drop and does not expose the close status. Flush
        // explicitly in buffered(), then check the trailer after it returns.
        buffered(Writer::from_path(tmp.path())?, write)?;
        let file = tmp.as_file();
        let offset = file
            .metadata()?
            .len()
            .checked_sub(EOF.len() as u64)
            .context("missing BGZF trailer")?;
        let mut trailer = [0; EOF.len()];
        file.read_exact_at(&mut trailer, offset)?;
        ensure!(trailer == EOF, "incomplete BGZF output");
        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_stream_and_failed_replacement() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("empty.vcf.gz");
        bgzf_output(&path, |_| Ok(()))?;
        assert_eq!(std::fs::read(&path)?, EOF);
        let result = bgzf_output(&path, |writer| {
            writer.write_all(&vec![b'A'; 300_000])?;
            anyhow::bail!("interrupted")
        });
        assert!(result.is_err());
        assert_eq!(std::fs::read(path)?, EOF);
        assert_eq!(dir.path().read_dir()?.count(), 1);
        Ok(())
    }
}
