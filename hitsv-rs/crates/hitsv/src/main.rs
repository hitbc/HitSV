//! Command-line entry point. Validate output destinations before opening logs,
//! then dispatch with a shared alignment budget and report chained errors.
#![forbid(unsafe_code)]
use anyhow::{Context, Result};
use clap::{ArgMatches, CommandFactory, FromArgMatches};
use hitsv::{
    cli::{Cli, Command},
    io,
    reference::Reference,
    repeats,
    stats::Stats,
    tools,
};
use std::{fs::OpenOptions, path::Path, process::ExitCode, time::Instant};
use tracing_subscriber::{EnvFilter, fmt::writer::BoxMakeWriter};

#[global_allocator]
static ALLOCATOR: mimalloc::MiMalloc = mimalloc::MiMalloc;

/// The explicit log filter wins over RUST_LOG. Keep stdout reserved for data.
fn init_logs(cli: &Cli) -> Result<()> {
    let filter = match &cli.log_level {
        Some(value) => EnvFilter::try_new(value)?,
        None => std::env::var("RUST_LOG")
            .ok()
            .filter(|s| !s.trim().is_empty())
            .map(EnvFilter::try_new)
            .transpose()?
            .unwrap_or_else(|| EnvFilter::new("info")),
    };
    let writer = if let Some(path) = &cli.log_file {
        let file = OpenOptions::new()
            .create(true)
            .append(true)
            .open(path)
            .with_context(|| format!("open log {}", path.display()))?;
        BoxMakeWriter::new(std::sync::Mutex::new(file))
    } else {
        BoxMakeWriter::new(std::io::stderr)
    };
    tracing_subscriber::fmt()
        .with_env_filter(filter)
        .with_writer(writer)
        .with_ansi(false)
        .with_target(false)
        .compact()
        .try_init()
        .map_err(|e| anyhow::anyhow!("set up logging: {e}"))
}

fn execute(cli: &Cli) -> Result<()> {
    let budget = cli
        .alignment_memory_mib
        .get()
        .checked_mul(1 << 20)
        .context("alignment memory budget is too large")?;
    let start = Instant::now();
    let cmd = &cli.command;
    match cmd {
        Command::SrsTransReads {
            reference,
            bam,
            output,
            mate_chr,
        } => {
            Reference::open(reference)?;
            io::trans_reads(
                reference,
                bam,
                output,
                mate_chr.as_deref(),
                cli.threads.get(),
            )?;
        }
        Command::Call(options) => hitsv::call::run(options, cli.threads.get(), budget)?,
        _ => io::output(Path::new("-"), |out| {
            match cmd {
                Command::NgsBamStat { reference, bam } => {
                    Reference::open(reference)?;
                    serde_json::to_writer_pretty(&mut *out, &Stats::estimate(reference, bam)?)?;
                    writeln!(out)?;
                }
                Command::SrsFaStat { reference } | Command::FaStatBed { reference } => {
                    let r = Reference::open(reference)?;
                    repeats::build(&r, matches!(cmd, Command::FaStatBed { .. }), out)?;
                }
                Command::Tools(tool) => tools::run(tool, budget, out)?,
                Command::NgsMerging {
                    targets,
                    joint_vcf,
                    sample_dir,
                } => {
                    hitsv::cohort::Cohort::open(&targets.reference, targets.contig_list.as_deref())?
                        .merge(joint_vcf, sample_dir, out)?
                }
                Command::NgsFc {
                    targets,
                    vcf,
                    bam,
                    local_repeat,
                    sample_id,
                } => {
                    hitsv::cohort::Cohort::open(&targets.reference, targets.contig_list.as_deref())?
                        .force(vcf, bam, local_repeat, *sample_id, budget, out)?
                }
                Command::Call(_) | Command::SrsTransReads { .. } => unreachable!(),
            }
            Ok(())
        })?,
    }
    tracing::debug!(elapsed_ms = start.elapsed().as_millis(), "finished");
    Ok(())
}

fn cli_paths<'a>(matches: &'a ArgMatches, paths: &mut Vec<&'a Path>) {
    for id in matches.ids() {
        if id.as_str() != "log_file"
            && let Ok(Some(path)) = matches.try_get_one::<std::path::PathBuf>(id.as_str())
        {
            paths.push(path);
        }
    }
    if let Some((_, sub)) = matches.subcommand() {
        cli_paths(sub, paths);
    }
}

/// Check paths before creating a log so a collision cannot append to an input.
/// Some tool outputs are inferred from directories, so validate those as well.
fn parse_and_execute() -> Result<()> {
    let matches = Cli::command().get_matches();
    let cli = Cli::from_arg_matches(&matches).unwrap_or_else(|err| err.exit());
    if let Some(log) = &cli.log_file {
        let mut paths = Vec::new();
        cli_paths(&matches, &mut paths);
        match &cli.command {
            Command::Tools(hitsv::cli::Tool::ContextAnno { vcfs, .. }) => {
                paths.extend(vcfs.split(',').map(Path::new))
            }
            Command::Tools(hitsv::cli::Tool::Joint { .. }) => {
                paths.extend(tools::joint::LOGS.map(Path::new))
            }
            _ => {}
        }
        io::register_log(log, &paths)?;
        // Opening the log before checking later samples would append
        // progress or even the conflict diagnostic itself to a VCF.
        match &cli.command {
            Command::NgsMerging {
                joint_vcf,
                sample_dir,
                ..
            } => hitsv::cohort::check_merge_log(joint_vcf, sample_dir)?,
            Command::Tools(hitsv::cli::Tool::ContigFileSplit { list, .. }) => {
                tools::check_split_log(list)?
            }
            _ => {}
        }
    }
    init_logs(&cli)?;
    let result = execute(&cli);
    // The terminal always receives the full error chain. When the caller
    // selected a separate log, also record it beside the progress events.
    if let Err(error) = &result
        && cli.log_file.is_some()
        && !broken_pipe(error)
    {
        tracing::error!(error = %format_args!("{error:#}"), "command failed");
    }
    result
}

fn broken_pipe(error: &anyhow::Error) -> bool {
    error
        .downcast_ref::<std::io::Error>()
        .is_some_and(|e| e.kind() == std::io::ErrorKind::BrokenPipe)
}

fn main() -> ExitCode {
    match parse_and_execute() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) if broken_pipe(&e) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("hitsv: {e:#}");
            ExitCode::FAILURE
        }
    }
}
