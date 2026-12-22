//! Present the clap command tree by workflow. Aliases are registered once,
//! accepted by clap and shown only in detailed help.
use clap::{Arg, ArgAction, Command};
use std::fmt::Write;

pub(super) const LOG_LEVEL: &str = "\
Select a level or a module filter. --log-level overrides RUST_LOG.
If neither is set, the default is info.

  off     Disable tracing
  error   Errors only
  warn    Warnings and errors
  info    Progress and summary statistics
  debug   Execution and scheduling details
  trace   Detailed algorithm diagnostics (high volume)

Use warn,hitsv::call::srs=trace to trace only the short-read module.";

const QUICK_START: &str = "\
Examples:
  hitsv call -r ref.fa -l hifi.bam -p HIFI -o hifi.vcf
  hitsv call -r ref.fa -l ont.bam -p ONT_Q20 -o ont.vcf
  hitsv srs-index-repeats ref.fa > ref.idx
  hitsv call -r ref.fa -n short.bam -I ref.idx -o short.vcf";

fn section(name: &str) -> &'static str {
    match name {
        "call" => "Variant calling",
        "srs-stats" | "srs-index-repeats" | "srs-extract-pairs" => {
            "Short-read preparation (SRS and Hybrid)"
        }
        "cohort-merge" | "cohort-genotype" => "Cohort analysis",
        "repeat-bed" | "tools" => "Utilities",
        "get-ref-region" | "dump-ref-by-region" | "split-fasta" | "reverse-complement"
        | "align-seq" => "Sequence utilities",
        "complex-sv-regions" | "group-contigs-by-region" | "joint-contig-analysis" => {
            "Complex variant analysis"
        }
        "breakpoint-divergence" | "alignment-difference-stats" => "Alignment analysis",
        "window-signals-srs" | "window-signals-lrs" | "annotate-windows" => {
            "Genomic windows (all FASTA contigs by default)"
        }
        _ => "Other commands",
    }
}

fn aliases(names: &[&str], prefix: &str) -> String {
    let label = if names.len() == 1 { "alias" } else { "aliases" };
    format!("[{label}: {prefix}{}]", names.join(&format!(", {prefix}")))
}

fn option_help(arg: Arg) -> Arg {
    let Some(names) = arg.get_all_aliases() else {
        return arg;
    };
    let text = arg
        .get_long_help()
        .or_else(|| arg.get_help())
        .cloned()
        .unwrap_or_default();
    let help = format!("{text}\n{}", aliases(&names, "--"));
    arg.long_help(help)
}

fn leaf_help(cmd: Command) -> Command {
    let cmd = cmd.mut_args(option_help);
    let names: Vec<_> = cmd.get_all_aliases().collect();
    if names.is_empty() {
        return cmd;
    }
    let about = cmd
        .get_long_about()
        .or_else(|| cmd.get_about())
        .cloned()
        .unwrap_or_default();
    let text = format!("{about}\n{}", aliases(&names, ""));
    cmd.long_about(text)
}

// clap has a single subcommand heading. For the two menus, group its actual
// children in declaration order. Use clap itself to render the global options.
fn menu(cmd: Command, globals: &[Arg], root: bool) -> Command {
    let mut flags = Command::new("hitsv")
        .version(env!("CARGO_PKG_VERSION"))
        .args(
            globals
                .iter()
                .filter(|arg| root || arg.is_global_set())
                .cloned(),
        )
        .disable_version_flag(true)
        .disable_help_flag(true)
        .help_template("{all-args}");
    let mut short = String::new();
    let mut long = String::new();
    let width = cmd
        .get_subcommands()
        .map(|c| c.get_name().len())
        .max()
        .unwrap_or_default();
    let mut previous = "";
    for sub in cmd.get_subcommands() {
        let name = sub.get_name();
        let heading = section(name);
        if heading != previous {
            for text in [&mut short, &mut long] {
                if !text.is_empty() {
                    text.push('\n');
                }
                writeln!(text, "{heading}:").unwrap();
            }
            previous = heading;
        }
        let about = sub.get_about().cloned().unwrap_or_default();
        let line = format!("  {name:width$}  {about}\n");
        short.push_str(&line);
        long.push_str(&line);
        let names: Vec<_> = sub.get_all_aliases().collect();
        if !names.is_empty() {
            let label = aliases(&names, "");
            // The original genomic_contest_* names can fill most of a line.
            if width + 4 + label.len() <= 80 {
                writeln!(long, "  {:width$}  {label}", "").unwrap();
            } else {
                for name in names {
                    writeln!(long, "  {:width$}  [alias: {name}]", "").unwrap();
                }
            }
        }
    }
    write!(short, "\n{}", flags.render_help().to_string().trim_end()).unwrap();
    write!(
        long,
        "\n{}",
        flags.render_long_help().to_string().trim_end()
    )
    .unwrap();
    if root {
        write!(long, "\n\n{QUICK_START}").unwrap();
    }
    let path = if root { "hitsv" } else { "hitsv tools" };
    for text in [&mut short, &mut long] {
        write!(
            text,
            "\n\nRun '{path} <COMMAND> --help' for detailed usage."
        )
        .unwrap();
    }
    let template = if root {
        "{name} {version}\n{about}\n\n{usage-heading} {usage}{after-help}"
    } else {
        "{about}\n\n{usage-heading} {usage}{after-help}"
    };
    cmd.help_template(template)
        .after_help(short)
        .after_long_help(long)
}

pub(super) fn configure(cmd: Command) -> Command {
    // Register clap's native actions in the final heading instead of
    // leaving a one-line "Options" section ahead of the input arguments.
    let cmd = cmd
        .disable_help_flag(true)
        .disable_version_flag(true)
        .arg(
            Arg::new("help")
                .short('h')
                .long("help")
                .global(true)
                .action(ArgAction::Help)
                .help_heading("General")
                .help("Show brief help (-h) or detailed help (--help)"),
        )
        .arg(
            Arg::new("version")
                .short('V')
                .long("version")
                .action(ArgAction::Version)
                .help_heading("General")
                .help("Print version"),
        );
    let globals = cmd.get_arguments().cloned().collect::<Vec<_>>();
    let cmd = cmd.mut_subcommands(|sub| {
        if sub.get_name() == "tools" {
            menu(sub.mut_subcommands(leaf_help), &globals, false)
        } else {
            leaf_help(sub)
        }
    });
    menu(cmd, &globals, true)
}
