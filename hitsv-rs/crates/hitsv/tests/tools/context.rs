//! Small coordinate-sorted read and VCF fixtures for the density, clustering,
//! contig and genomic context commands. Coordinates match check-tools.py.
use super::{
    gzip,
    reads::{dna, record, write_bam},
    reject, tool,
};
use anyhow::Result;
use hitsv::dna::Generator;
use rust_htslib::bam::record::{
    Aux,
    Cigar::{Ins, Match},
};
use std::{fs, path::Path};

const HEADER: &str = "##fileformat=VCFv4.2\n##contig=<ID=chrA,length=75000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n";

fn data(dir: &Path) -> Result<String> {
    let genome = String::from_utf8(dna(&mut Generator(71), 75_000))?;
    fs::write(dir.join("ref.fa"), format!(">chrA\n{genome}\n"))?;
    let mut reads = vec![];
    for i in 0..8 {
        let mut seq = genome.as_bytes()[18_005..22_005].to_vec();
        let ops = if i < 4 {
            seq.splice(2000..2000, [b'G'; 81]);
            vec![Match(2000), Ins(81), Match(2000)]
        } else {
            vec![Match(4000)]
        };
        let mut r = record(&format!("lrs-{i}"), 18005, &seq, ops);
        r.push_aux(b"NM", Aux::U8(if i < 4 { 81 } else { 0 }))?;
        reads.push(r);
    }
    write_bam(&dir.join("test.bam"), &["chrA"], genome.len(), reads)?;
    let mut sites = String::from(HEADER);
    for (pos, kind, n, gt) in [
        (20005, "INS", 81, "1|0"),
        (26345, "INS", 65, "0|1"),
        (26565, "DEL", 89, "1|1"),
        (26655, "INS", 71, "1|0"),
        (43100, "INS", 90, "1|0"),
    ] {
        let anchor = &genome[pos - 1..pos];
        sites.push_str(&format!(
            "chrA\t{pos}\t.\t{anchor}\t<{kind}>\t60\tPASS\tSVTYPE={kind};SVLEN={n}\tGT\t{gt}\n"
        ));
    }
    fs::write(dir.join("sites.vcf"), sites)?;
    Ok(genome)
}

#[test]
fn cluster_symbolic_deletions_and_split_contigs_by_region() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let genome = data(dir)?;
    let regions = tool(dir, &["complex-sv-regions", "sites.vcf", "300", "50"])?;
    assert_eq!(regions.matches("TRUE_POS").count(), 4);
    assert!(regions.contains("HAP2"));
    let mut windows = 0;
    for line in regions.lines().filter(|line| line.ends_with("500W")) {
        let fields: Vec<_> = line.split('\t').collect();
        assert_eq!(
            fields[2].parse::<usize>()? - fields[1].parse::<usize>()?,
            500
        );
        windows += 1;
    }
    assert!(windows > 0);
    let signed = fs::read_to_string(dir.join("sites.vcf"))?.replace("SVLEN=89", "SVLEN=-89");
    gzip(&dir.join("sites.gz"), signed.as_bytes())?;
    assert_eq!(
        regions,
        tool(dir, &["csv_region_500w", "sites.gz", "300", "50"])?
    );

    fs::create_dir(dir.join("sample_A"))?;
    let source = "sample_A/contig";
    let text = concat!(
        "REF_REGION=chrA:19000-21000\tSTAT=PASS\tGT:QU:GQ:GI:CI:CN=1/1:20:30:2:0:1\t",
        "SUP_R:UNSUP_R:FULL_COVER_R:CLIP_AT_LEFT:CLIP_AT_RIGHT:IS_FINAL=2:0:2:0:0:1\tCONTIG_STR=CGACTTGAC\n",
        "REF_REGION=chrA:32200-32400\tSTAT=NO_ENOUGH_READ_SUPPORT\n"
    );
    fs::write(dir.join(source), text)?;
    fs::write(dir.join("list"), format!("{source}\n"))?;
    reject(
        dir,
        &[
            "tools",
            "contig_file_split",
            "list",
            "reject",
            "ref.fa",
            "--log-file",
            source,
            "--log-level",
            "info",
        ],
        1,
    )?;
    assert_eq!(fs::read_to_string(dir.join(source))?, text);
    assert!(!dir.join("reject").exists());
    tool(dir, &["group-contigs-by-region", "list", "out", "ref.fa"])?;
    tool(dir, &["contig_file_split", "list", "legacy", "ref.fa"])?;
    for file in dir.join("out").read_dir()? {
        let file = file?;
        assert_eq!(
            fs::read(file.path())?,
            fs::read(dir.join("legacy").join(file.file_name()))?
        );
    }
    assert_eq!(dir.join("out").read_dir()?.count(), 2);
    assert_eq!(
        fs::read_to_string(dir.join("out/chrA_19000_21000"))?
            .lines()
            .collect::<Vec<_>>(),
        [
            ">refchrA_19000_21000",
            &genome[18999..21000],
            ">sample_A_chrA_19000_21000_0",
            "CGACTTGAC"
        ]
    );
    // Missing contigs are emitted as reference only, padded by 500 bp per end.
    assert_eq!(
        fs::read_to_string(dir.join("out/chrA_31700_32900"))?
            .lines()
            .collect::<Vec<_>>(),
        [">refchrA_31700_32900", &genome[31699..32900]]
    );
    Ok(())
}

/// Compare the canonical command and the original C name
/// on the same data, including every column and header in the output.
fn check_spellings(
    dir: &std::path::Path,
    [name, alias]: [&str; 2],
    args: &[&str],
) -> Result<String> {
    let run = |name: &str| tool(dir, &[&[name][..], args].concat());
    let output = run(name)?;
    assert_eq!(run(alias)?, output, "{alias}");
    Ok(output)
}

#[test]
fn entropy_and_density_cover_empty_regions_and_optional_bed_headers() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    data(dir)?;
    let bed = dir.join("regions.bed");
    let entropy = [
        "breakpoint-divergence",
        "regions.bed",
        "ref.fa",
        "sites.vcf",
        "test.bam",
        "50",
    ];
    let density = [
        "alignment-difference-stats",
        "regions.bed",
        "ref.fa",
        "test.bam",
    ];
    fs::write(&bed, "#chrom\tstart\tend\nchrA\t19000\t21000\n")?;
    let scores = check_spellings(dir, [entropy[0], "entropy_analysis"], &entropy[1..])?;
    assert_eq!(scores, "chrA:19000-21000\t0.000000\t200\n");
    fs::write(&bed, "#chrom\tstart\tend\nchrA\t16000\t24000\n")?;
    let rows = check_spellings(dir, [density[0], "small_var_den"], &density[1..])?;
    assert!(rows.contains("N_SNP=0;N_match_base=32000;N_INS=4;N_DEL=0;len_INS=324;len_DEL=0"));
    fs::write(&bed, "chrA\t16000\t24000\n")?;
    assert_eq!(rows, tool(dir, &density)?);
    fs::write(bed, "chrA\t100\t200\n")?;
    assert!(!tool(dir, &density)?.to_ascii_lowercase().contains("nan"));
    assert_eq!(tool(dir, &entropy)?, "chrA:100-200\t0.000000\t10\n");
    Ok(())
}

#[test]
fn context_counts_and_repeat_annotations_follow_window_geometry() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let genome = data(dir)?;
    let mut reads = vec![];
    for i in 9000..9004 {
        let mut seq = genome.as_bytes()[i..i + 120].to_vec();
        seq.splice(60..60, [b'A'; 30]);
        let mut r = record(
            &format!("pair{i}"),
            i,
            &seq,
            vec![Match(60), Ins(30), Match(60)],
        );
        r.set_flags(99);
        r.set_mtid(0);
        r.set_mpos((i + 300) as i64);
        r.set_insert_size(450);
        r.push_aux(b"NM", Aux::U8(30))?;
        reads.push(r);
    }
    write_bam(&dir.join("short.bam"), &["chrA"], genome.len(), reads)?;
    for (mode, input, width, step, expected) in [
        ("LRS", "test.bam", 600, 300, 8),
        ("SRS", "short.bam", 600, 300, 8),
        ("SRS", "short.bam", 450, 150, 12),
    ] {
        let suffix = mode.to_ascii_lowercase();
        let out = check_spellings(
            dir,
            [
                &format!("window-signals-{suffix}"),
                &format!("genomic_contest_Analysis_{mode}"),
            ],
            &["ref.fa", input, &width.to_string(), &step.to_string()],
        )?;
        let mut sum = 0;
        for line in out.lines().skip(1) {
            let cols: Vec<usize> = line
                .split_whitespace()
                .map(str::parse)
                .collect::<Result<_, _>>()?;
            assert_eq!(cols[2] - cols[1], width);
            sum += cols[3];
        }
        assert_eq!(sum, expected);
    }
    fs::write(
        dir.join("resolved.vcf"),
        format!(
            "{HEADER}chrA\t19215\t.\tC\tC{}\t60\tPASS\tSVTYPE=INS;SVLEN=67\tGT\t1|0\n",
            "A".repeat(67)
        ),
    )?;
    fs::write(
        dir.join("repeat.idx"),
        "600\t300\t0\n0\t19200\t40\n0\t21000\t80\n",
    )?;
    fs::write(dir.join("confident.bed"), "chrA\t18500\t20200\n")?;
    let anno = check_spellings(
        dir,
        ["annotate-windows", "genomic_contest_Analysis_ANNO"],
        &["ref.fa", "resolved.vcf", "repeat.idx", "confident.bed"],
    )?;
    assert!(anno.contains("0\t19200\t19800\tINS\t64\t40\t1\t"), "{anno}");
    Ok(())
}

/// Four windows per contig. BAM order differs from FASTA order and most
/// contigs have no reads. Filtered TSVs must be exact slices of full TSVs.
#[test]
fn window_selection_preserves_fasta_and_global_window_ids() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let seq = "ACGT".repeat(225);
    let mut fasta = String::new();
    let mut first24 = String::new();
    for i in 0..26 {
        fasta.push_str(&format!(">c{i}\n{seq}\n"));
        if i < 24 {
            first24.push_str(&format!("c{i}\n"));
        }
    }
    fs::write(dir.join("ref.fa"), fasta)?;
    fs::write(dir.join("first24"), first24)?;
    fs::write(dir.join("subset"), "c25\r\nc1\r\n\r\nc25\r\n")?;
    let mut bases = seq.as_bytes()[240..360].to_vec();
    bases.splice(60..60, [b'A'; 60]);
    let r = record("r", 240, &bases, vec![Match(60), Ins(60), Match(60)]);
    write_bam(&dir.join("reads.bam"), &["c25", "c1"], seq.len(), vec![r])?;
    fs::write(
        dir.join("repeat.idx"),
        "600\t300\t0\n25\t300\t20\n25\t300\t80\n",
    )?;
    fs::write(dir.join("high.bed"), "c25\t301\t302\n")?;
    fs::write(
        dir.join("in.vcf"),
        format!("{HEADER}c25\t301\t.\tA\t<INS>\t60\tPASS\tSVTYPE=INS;SVLEN=60\tGT\t0/1\n"),
    )?;
    for args in [
        ["window-signals-srs", "ref.fa", "reads.bam", "600", "300"],
        ["window-signals-lrs", "ref.fa", "reads.bam", "600", "300"],
        [
            "annotate-windows",
            "ref.fa",
            "in.vcf",
            "repeat.idx",
            "high.bed",
        ],
    ] {
        let all = tool(dir, &args)?;
        let selected = |file| tool(dir, &[&args[..], &["--contig-list", file]].concat());
        let lines = all.split_inclusive('\n').collect::<Vec<_>>();
        assert_eq!(lines.len(), 1 + 26 * 4, "{args:?}");
        assert_eq!(selected("first24")?, lines[..97].concat());
        assert_eq!(
            selected("subset")?,
            [&lines[..1], &lines[5..9], &lines[101..]].concat().concat()
        );
        if args[0] == "annotate-windows" {
            assert_eq!(lines[102], "25\t300\t900\tINS\t101\t80\t1\t\n");
        } else {
            assert!(lines[102].starts_with("25\t300\t900\t1\t"), "{all}");
        }
        for invalid in ["c25\nC25\n", "\r\n \n"] {
            fs::write(dir.join("bad"), invalid)?;
            let error = reject(
                dir,
                &[&["tools"][..], &args, &["--contig-list", "bad"]].concat(),
                1,
            )?;
            assert!(error.contains("--contig-list"), "{error}");
        }
        reject(
            dir,
            &[
                &["tools"][..],
                &args,
                &["--contig-list", "subset", "--log-file", "subset"],
            ]
            .concat(),
            1,
        )?;
        assert_eq!(
            fs::read_to_string(dir.join("subset"))?,
            "c25\r\nc1\r\n\r\nc25\r\n"
        );
    }
    fs::write(dir.join("repeat.idx"), "600\t300\t0\n26\t0\t30\n")?;
    let error = reject(
        dir,
        &[
            "tools",
            "annotate-windows",
            "ref.fa",
            "in.vcf",
            "repeat.idx",
            "high.bed",
        ],
        1,
    )?;
    assert!(error.contains("unknown FASTA ID 26"), "{error}");
    Ok(())
}
