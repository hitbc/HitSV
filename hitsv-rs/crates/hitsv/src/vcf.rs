//! HitSV text records, headers and output destinations. Input compression
//! is detected by magic bytes. Only explicit VCF file paths select BGZF.
mod header;
mod reader;
mod record;
mod writer;

pub(crate) use header::forced as forced_header;
pub(crate) use reader::visit;
pub(crate) use record::Record;
pub(crate) use writer::CallWriter;

use crate::io;
use anyhow::Result;
use std::{io::Write, path::Path};

pub(crate) fn output(path: &Path, write: impl FnOnce(&mut dyn Write) -> Result<()>) -> Result<()> {
    match path.extension().and_then(|ext| ext.to_str()) {
        Some("gz" | "bgz" | "bgzf") => io::bgzf_output(path, write),
        _ => io::output(path, write),
    }
}
