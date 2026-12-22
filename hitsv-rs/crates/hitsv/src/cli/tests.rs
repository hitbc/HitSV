use super::*;
use clap::CommandFactory;

#[test]
fn upstream_options_and_commands() {
    Cli::command().debug_assert();
    let app = Cli::command();
    let call = app.find_subcommand("call").unwrap();
    assert!(
        call.get_arguments()
            .any(|a| a.get_long() == Some("long-reads"))
    );
    assert_eq!(app.get_subcommands().count(), 8);
    assert_eq!(
        app.find_subcommand("tools")
            .unwrap()
            .get_subcommands()
            .count(),
        13
    );
}

#[test]
fn modes_and_presets() {
    for (args, mode) in [
        ("-l a -p CCS", Mode::Long),
        ("-n b -I idx -T st -L tl", Mode::Short),
        ("-n a -l b -I idx -k profile -P M2", Mode::Hybrid),
    ] {
        let c = Cli::try_parse_from(
            ["hitsv", "call", "-r", "ref"]
                .into_iter()
                .chain(args.split_whitespace()),
        )
        .unwrap();
        let Command::Call(call) = c.command else {
            panic!()
        };
        assert_eq!(call.mode().unwrap(), mode);
        assert!(call.emit_small());
    }
    let c = Cli::try_parse_from([
        "hitsv",
        "call",
        "-r",
        "ref",
        "-l",
        "a",
        "-p",
        "err_prone",
        "-B",
        "PURE_STR",
    ])
    .unwrap();
    let Command::Call(call) = c.command else {
        panic!()
    };
    assert!(!call.emit_small());
    for name in ["srs_bam_stat", "ngs_bam_stat"] {
        assert!(Cli::try_parse_from(["hitsv", name, "ref", "bam"]).is_ok());
    }
    for name in ["srs_fa_stat", "fa_stat", "fa_stat_bed"] {
        assert!(Cli::try_parse_from(["hitsv", name, "ref"]).is_ok());
    }
}

#[test]
fn reject_incomplete_or_removed_options() {
    for args in [
        "",
        "-n b",
        "-l a -e 0",
        "-l a -R b",
        "-l a -x b",
        "-l a -X b",
        "-l a -f 3",
        "-l a -t 0",
    ] {
        let c = Cli::try_parse_from(
            ["hitsv", "call", "-r", "ref"]
                .into_iter()
                .chain(args.split_whitespace()),
        );
        assert!(c.is_err(), "{args}");
    }
}
