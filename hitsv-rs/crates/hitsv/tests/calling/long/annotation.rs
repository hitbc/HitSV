//! Distinguish a reversed replacement from a copied segment whose donor
//! survives, or an almost-reversed segment containing a substitution.
use super::{Event, call, dataset, records};
use crate::command::reject;
use anyhow::Result;

#[test]
fn inversion_requires_a_matching_deletion_and_exact_reverse_complement() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let sizes = [50, 55, 60, 80, 100, 150, 200, 300, 500, 700];
    let mut cases = vec![];
    for len in sizes {
        for (label, delete, mutate) in [
            ("inv", true, false),
            ("ins", false, false),
            ("sub", true, true),
        ] {
            cases.push((
                format!("{label}{len}"),
                Event::Reverse {
                    len,
                    delete,
                    mutate,
                },
            ));
        }
    }
    let inputs: Vec<_> = cases
        .iter()
        .map(|(name, event)| (name.as_str(), *event))
        .collect();
    dataset(dir, &inputs)?;
    for preset in ["asm5", "m2"] {
        let tagged = call(dir, &["-P", preset])?;
        let rows = records(&tagged)?;
        for (name, _) in &cases {
            let info: Vec<_> = rows
                .iter()
                .filter_map(|row| {
                    let mut cols = row.split('\t');
                    (cols.next()? == name).then(|| cols.nth(6).unwrap())
                })
                .collect();
            assert!(!info.is_empty(), "no records for {name} {preset}");
            let mut kinds: Vec<_> = info
                .iter()
                .filter(|s| s.contains("HITSV_CAND=INV"))
                .map(|s| s.split(';').find(|v| v.starts_with("SVTYPE=")).unwrap())
                .collect();
            kinds.sort_unstable();
            if name.starts_with("inv") {
                assert_eq!(kinds, ["SVTYPE=DEL", "SVTYPE=INS"], "{name} {preset}");
            } else {
                assert!(kinds.is_empty(), "{name} {preset}");
            }
        }
        // At 90 bases only the first four positive pairs lose their tags.
        let expected: String = std::str::from_utf8(&tagged)?
            .split_inclusive('\n')
            .map(|row| match row.split('\t').next() {
                Some("inv50" | "inv55" | "inv60" | "inv80") => row.replace(";HITSV_CAND=INV", ""),
                _ => row.into(),
            })
            .collect();
        assert_eq!(
            call(dir, &["-P", preset, "--annotation-min-len", "90"])?,
            expected.as_bytes()
        );
        let untagged: String = std::str::from_utf8(&tagged)?
            .split_inclusive('\n')
            .filter(|s| !s.starts_with("##INFO=<ID=HITSV_CAND,"))
            .map(|s| s.replace(";HITSV_CAND=INV", ""))
            .collect();
        assert_eq!(
            call(dir, &["-P", preset, "--no-annotation"])?,
            untagged.as_bytes()
        );
    }
    Ok(())
}

#[test]
fn duplication_threshold_excludes_the_vcf_anchor() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    dataset(dir, &[("dup", Event::Dup)])?;
    let original = String::from_utf8(call(dir, &[])?)?;
    assert_eq!(original.matches(";HITSV_CAND=DUP").count(), 1);
    assert_eq!(
        call(dir, &["--annotation-min-len", "80"])?,
        original.as_bytes()
    );
    assert_eq!(
        call(dir, &["--annotation-min-len", "81"])?,
        original.replace(";HITSV_CAND=DUP", "").as_bytes()
    );
    assert!(
        reject(
            dir,
            &[
                "call",
                "-r",
                "ref.fa",
                "-l",
                "long.bam",
                "--annotation-min-len",
                "0"
            ],
            2
        )?
        .contains("--annotation-min-len")
    );
    Ok(())
}
