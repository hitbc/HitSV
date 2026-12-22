//! Stream one line at a time. The visitor can borrow even a large CONTIG
//! field without keeping the record or the input buffer alive.
use super::Record;
use crate::io;
use anyhow::{Context, Result};
use std::{io::BufRead, path::Path};

pub fn visit(path: &Path, mut f: impl FnMut(&Record<'_>) -> Result<()>) -> Result<()> {
    let mut reader = io::reader(path)?;
    let mut line = String::new();
    let mut i = 0;
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        i += 1;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        Record::parse(line.trim_end_matches(['\n', '\r']))
            .and_then(|r| f(&r))
            .with_context(|| format!("{}:{i}", path.display()))?;
    }
    Ok(())
}
