//! Run the binary built for this Cargo invocation. Do not let a developer's
//! logging filter change a test's diagnostics, or write into the source tree.
use anyhow::Result;
use std::{
    path::Path,
    process::{Command, Output},
};

pub fn process(dir: &Path, args: &[&str]) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_hitsv"));
    cmd.current_dir(dir).env_remove("RUST_LOG").args(args);
    cmd
}

fn invoke(dir: &Path, args: &[&str]) -> Result<Output> {
    Ok(process(dir, args).output()?)
}

pub fn checked(dir: &Path, args: &[&str]) -> Result<Output> {
    let out = invoke(dir, args)?;
    assert!(
        out.status.success(),
        "{args:?} {}\n{}",
        out.status,
        String::from_utf8_lossy(&out.stderr)
    );
    Ok(out)
}

pub fn run(dir: &Path, args: &[&str]) -> Result<Vec<u8>> {
    Ok(checked(dir, args)?.stdout)
}

/// A signal, panic, or CLI syntax error cannot masquerade as a clean
/// rejection of a bad input file. Check the expected exit code explicitly.
pub fn reject(dir: &Path, args: &[&str], code: i32) -> Result<String> {
    let out = invoke(dir, args)?;
    let msg = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(code), "{args:?} {msg}");
    assert!(!msg.contains("panicked"), "{args:?} {msg}");
    assert!(
        out.stdout.is_empty(),
        "unexpected partial output for {args:?}"
    );
    Ok(msg.into_owned())
}
