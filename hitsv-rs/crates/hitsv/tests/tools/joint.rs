//! Semantic checks for both joint analysis modes. check-joint.py separately
//! compares all 14 files to the original executable byte for byte.
use super::{reads::dna, tool};
use anyhow::Result;
use hitsv::dna::Generator;
use std::{collections::BTreeSet, fmt::Write, fs, path::Path};

const REPORTS: [&str; 14] = [
    "CSV.main.log",
    "sub_region_detail.log",
    "csv_subregion_detail.log",
    "cluster.main.log",
    "cluster.ANNO.RM.log",
    "cluster.ANNO.TRF.log",
    "contig_VNTR_AND_ANNO.log",
    "var.main_NC.log",
    "var.anno_TRF_RM_NC.log",
    "contig.main_NC.log",
    "var.main.log",
    "var.anno_TRF_RM.log",
    "contig.main.log",
    "nestedStructures.log",
];

fn fixture(dir: &Path, nested: bool) -> Result<String> {
    let mut rng = Generator(319);
    let mut seq = |n| String::from_utf8(dna(&mut rng, n)).unwrap();
    let left = seq(300);
    let middle = seq(600);
    let right = seq(400);
    let reference = format!("{left}{}{middle}{right}", "AGCGC".repeat(28));
    let insert = seq(98);
    let inserted =
        |pos: usize, bases: &str| format!("{}{bases}{}", &reference[..pos], &reference[pos..]);
    let mut sequences = vec![
        ("refchr1_1501_2940", reference.clone()),
        ("HG1_chr1_1501_2940_0", reference.clone()),
        ("HG2_chr1_1501_2940_0", inserted(820, &insert)),
        ("HG2_chr1_1501_2940_1", inserted(820, &insert)),
        (
            "HG3_chr1_1501_2940_0",
            format!("{left}{}{middle}{right}", "AGCGC".repeat(44)),
        ),
        (
            "HG4_chr1_1501_2940_0",
            format!("{}{}", &reference[..1080], &reference[1180..]),
        ),
        ("HG5_chr1_1501_2940_0", inserted(1220, &"ACGT".repeat(31))),
    ];
    if nested {
        let shared = seq(240);
        let child = format!("{}{}{}", &shared[..120], seq(70), &shared[120..]);
        sequences.extend([
            ("HG6_chr1_1501_2940_0", inserted(680, &shared)),
            ("HG7_chr1_1501_2940_0", inserted(680, &child)),
            ("HG8_chr1_1501_2940_0", inserted(830, &seq(140))),
        ]);
    }
    let mut fasta = String::new();
    let mut rm = String::from("header\nquery\n\n");
    let mut trf = String::new();
    for (name, bases) in sequences {
        writeln!(fasta, ">{name}\n{bases}")?;
        let end = if name.starts_with("HG3") { 520 } else { 440 };
        writeln!(
            trf,
            "@{name}\n301 {end} 5 {} 5 100 0 200 20 40 40 0 1.5 AGCGC {} AAA CCC",
            (end - 300) / 5,
            &bases[300..end]
        )?;
        if name.starts_with("HG2") {
            writeln!(
                rm,
                " 500 4.5 1 2 {name} 821 918 (620) + AluY SINE/Alu 1 98 (0) 1"
            )?;
        } else if name.starts_with("HG5") {
            writeln!(
                rm,
                " 500 4.5 1 2 {name} 1221 1344 (220) + ACGT Simple_repeat 1 124 (0) 1"
            )?;
        }
    }
    fs::write(dir.join("input.fa"), fasta)?;
    fs::write(dir.join("RM.out"), rm)?;
    fs::write(dir.join("TRF.out"), trf)?;
    Ok(insert)
}

fn check(nested: bool) -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let insert = fixture(tmp.path(), nested)?;
    for platform in ["HPRC", "ONT"] {
        let dir = tmp.path().join(platform);
        fs::create_dir(&dir)?;
        tool(
            &dir,
            &[
                "FC_joint_ana",
                "../input.fa",
                "../RM.out",
                "../TRF.out",
                platform,
            ],
        )?;
        let actual = dir
            .read_dir()?
            .map(|entry| entry.unwrap().file_name().into_string().unwrap())
            .collect::<BTreeSet<_>>();
        assert_eq!(actual, REPORTS.map(str::to_owned).into_iter().collect());
        let read = |file: &str| fs::read_to_string(dir.join(file));
        for file in REPORTS {
            assert!(!read(file)?.is_empty(), "{platform} {file}");
        }
        let clusters = read("cluster.main.log")?;
        let groups: Vec<_> = clusters.split("Cluster ").collect();
        assert!(
            groups
                .iter()
                .any(|s| s.contains("refchr1") && s.contains("HG1_"))
        );
        assert!(groups.iter().any(|s| s.contains("HG2_chr1_1501_2940_0")
            && s.contains("HG2_chr1_1501_2940_1")
            && !s.contains("refchr1")));
        assert_eq!(
            clusters.matches("CLU_MAIN_").count(),
            if nested { 10 } else { 7 }
        );
        assert!(read("cluster.ANNO.RM.log")?.contains("SINE/Alu"));
        assert!(read("cluster.ANNO.TRF.log")?.contains("AGCGC"));
        assert!(read("var.main.log")?.contains(&insert));
        let calls = read("nestedStructures.log")?;
        if nested {
            assert!(
                calls.lines().any(|s| s.contains("HG6_")
                    && s.contains("HG7_")
                    && s.contains("Total_STR_LEN: 70,")),
                "{platform} {calls}"
            );
        } else {
            assert_eq!(calls.lines().count(), 1, "{platform} {calls}");
        }
    }
    Ok(())
}

#[test]
fn joint_clusters_identical_haplotypes_and_keeps_repeat_annotations() -> Result<()> {
    check(false)
}

#[test]
fn joint_recovers_an_insertion_inside_a_shared_insertion() -> Result<()> {
    check(true)
}
