//! File opening, streamed text input and commit-on-success output.
use anyhow::{Context, Result, ensure};
use flate2::read::MultiGzDecoder;
use rust_htslib::bam;
use std::{
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::Path,
};
use tempfile::NamedTempFile;

pub fn reader(path: &Path) -> Result<Box<dyn BufRead>> {
    check_log(path)?;
    let mut file = BufReader::with_capacity(
        128 << 10,
        File::open(path).with_context(|| format!("open {}", path.display()))?,
    );
    if file.fill_buf()?.starts_with(&[31, 139]) {
        Ok(Box::new(BufReader::with_capacity(
            128 << 10,
            MultiGzDecoder::new(file),
        )))
    } else {
        Ok(Box::new(file))
    }
}

pub fn indexed(path: &Path, reference: &Path) -> Result<bam::IndexedReader> {
    let mut f = bam::IndexedReader::from_path(path).with_context(|| {
        format!(
            "open indexed reads {} (check .bai, .csi or .crai)",
            path.display()
        )
    })?;
    f.set_reference(reference).with_context(|| {
        format!(
            "bind reference {} to {}",
            reference.display(),
            path.display()
        )
    })?;
    Ok(f)
}

pub fn sequential(path: &Path, reference: &Path) -> Result<bam::Reader> {
    let mut f =
        bam::Reader::from_path(path).with_context(|| format!("open reads {}", path.display()))?;
    f.set_reference(reference).with_context(|| {
        format!(
            "bind reference {} to {}",
            reference.display(),
            path.display()
        )
    })?;
    Ok(f)
}

pub fn primary(read: &bam::Record) -> bool {
    !read.is_supplementary() && !read.is_secondary() && !read.is_duplicate()
}

mod cigar;
mod sequence;
pub(crate) use cigar::{
    Runs as CigarRuns, Summary as CigarSummary, summarize as alignment_summary,
};
pub(crate) use sequence::{aligned_seq, resolve_at};
mod trans;
pub use trans::trans_reads;

pub fn is_stdout(path: &Path) -> bool {
    path == Path::new("stdout") || path == Path::new("-")
}

/// Compare existing hard links and symlinks, and also destinations whose
/// final component has not yet been created (e.g. the output and log).
fn same_path(a: &Path, b: &Path) -> bool {
    if a == b {
        return true;
    }
    #[cfg(unix)]
    if let (Ok(x), Ok(y)) = (a.metadata(), b.metadata()) {
        use std::os::unix::fs::MetadataExt;
        return x.dev() == y.dev() && x.ino() == y.ino();
    }
    fn resolved(p: &Path) -> Option<std::path::PathBuf> {
        p.canonicalize().ok().or_else(|| {
            let parent = p
                .parent()
                .filter(|s| !s.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            Some(parent.canonicalize().ok()?.join(p.file_name()?))
        })
    }
    resolved(a).is_some_and(|path| Some(path) == resolved(b))
}

fn check_distinct(path: &Path, inputs: &[&Path]) -> Result<()> {
    ensure!(
        !path.is_symlink() || path.exists(),
        "dangling output symlink {}",
        path.display()
    );
    ensure!(
        !path.exists() || path.is_file(),
        "expected regular output file {}",
        path.display()
    );
    let exists = path.exists();
    let suffix = path.extension().and_then(|x| x.to_str());
    for &input in inputs {
        ensure!(
            !same_path(path, input),
            "output {} would overwrite input or other destination {}",
            path.display(),
            input.display()
        );
        // Existing links to indexes need not have the same extension.
        // For new files only a matching suffix can create an index path.
        for ext in ["fai", "gzi", "crai", "bai", "csi", "tbi"] {
            if !exists && suffix != Some(ext) {
                continue;
            }
            let mut index = input.as_os_str().to_os_string();
            index.push(".");
            index.push(ext);
            for sidecar in [Path::new(&index), &input.with_extension(ext)] {
                ensure!(
                    (exists && !sidecar.exists()) || !same_path(path, sidecar),
                    "output {} conflicts with input index {}",
                    path.display(),
                    sidecar.display()
                );
            }
        }
    }
    Ok(())
}

// The CLI installs its single process-wide log sink once. Commands that
// discover further paths from input lists must check those paths too.
static LOG_PATH: std::sync::OnceLock<std::path::PathBuf> = std::sync::OnceLock::new();

pub fn register_log(path: &Path, paths: &[&Path]) -> Result<()> {
    check_distinct(path, paths)?;
    LOG_PATH
        .set(path.to_owned())
        .map_err(|_| anyhow::anyhow!("log file already configured"))
}

/// Check indirect inputs before the logger is opened. Preserve the
/// sidecar checks that protect paths supplied directly on the command line.
pub(crate) fn check_log_input(path: &Path) -> Result<()> {
    if let Some(log) = LOG_PATH.get() {
        check_distinct(log, &[path])?;
    }
    Ok(())
}

fn check_log(path: &Path) -> Result<()> {
    if let Some(log) = LOG_PATH.get() {
        ensure!(
            !same_path(log, path),
            "log {} conflicts with {}",
            log.display(),
            path.display()
        );
    }
    Ok(())
}

pub fn check_output(path: &Path, inputs: &[&Path]) -> Result<()> {
    check_log(path)?;
    check_distinct(path, inputs)
}

pub fn temp_for(path: &Path) -> Result<NamedTempFile> {
    let dir = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    NamedTempFile::new_in(dir)
        .with_context(|| format!("create temporary output in {}", dir.display()))
}

mod bgzf;
pub(crate) use bgzf::bgzf_output;

fn buffered(out: impl Write, write: impl FnOnce(&mut dyn Write) -> Result<()>) -> Result<()> {
    let mut writer = BufWriter::with_capacity(256 << 10, out);
    write(&mut writer)?;
    writer.flush()?;
    Ok(())
}

/// Finish the stream (including any compression trailer) before replacing
/// an existing destination. The temporary file lives on the same filesystem.
fn publish(path: &Path, write: impl FnOnce(&mut NamedTempFile) -> Result<()>) -> Result<()> {
    let mut tmp = temp_for(path)?;
    write(&mut tmp)?;
    tmp.persist(path)
        .with_context(|| format!("publish {}", path.display()))?;
    Ok(())
}

pub fn output(path: &Path, write: impl FnOnce(&mut dyn Write) -> Result<()>) -> Result<()> {
    if is_stdout(path) {
        buffered(io::stdout().lock(), write)
    } else {
        publish(path, |tmp| buffered(tmp.as_file_mut(), write))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn failed_writer_preserves_original() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("calls.vcf");
        std::fs::write(&path, b"original")?;
        assert!(check_output(&path, &[&path]).is_err());
        let alias = dir.path().join("other");
        std::fs::hard_link(&path, &alias)?;
        assert!(check_output(&path, &[&alias]).is_err());
        let fresh = dir.path().join("new");
        assert!(check_output(&fresh, &[&dir.path().join("./new")]).is_err());
        let fai = dir.path().join("calls.vcf.fai");
        std::fs::write(&fai, b"index")?;
        assert!(check_output(&fai, &[&path]).is_err());
        let link = dir.path().join("alias.log");
        std::fs::hard_link(&fai, &link)?;
        assert!(check_output(&link, &[&path]).is_err());
        let new_index = dir.path().join("sample.bam.bai");
        assert!(check_output(&new_index, &[&dir.path().join("sample.bam")]).is_err());
        let result = output(&path, |f| {
            f.write_all(b"incomplete")?;
            anyhow::bail!("interrupted")
        });
        assert!(result.is_err());
        assert_eq!(std::fs::read(path)?, b"original");
        Ok(())
    }
}
