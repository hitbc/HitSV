//! Pilot transport only. Each TSV row carries a local reference window,
//! the offset of VCF REF in that window, REF, and ALT.
use hitsv_annotation::{Evidence, classify};
use std::io::{self, BufRead, Write};

#[global_allocator]
static ALLOCATOR: mimalloc::MiMalloc = mimalloc::MiMalloc;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut out = io::BufWriter::new(io::stdout().lock());
    for line in io::stdin().lock().lines() {
        let line = line?;
        let mut fields = line.split('\t');
        let (Some(seq), Some(offset), Some(r), Some(a), None) = (
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
        ) else {
            return Err("expected four TSV columns".into());
        };
        let result = classify(
            seq.as_bytes(),
            offset.parse()?,
            r.as_bytes(),
            a.as_bytes(),
            50,
        );
        writeln!(
            out,
            "{}",
            match result {
                Evidence::Candidate(candidate) => candidate.label(),
                Evidence::ReferenceMismatch => "REF_MISMATCH",
                Evidence::Unresolved => "UNRESOLVED",
                Evidence::NoMatch => ".",
            }
        )?;
    }
    out.flush()?;
    Ok(())
}
