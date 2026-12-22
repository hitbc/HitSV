//! Header definitions for de novo calls and forced genotypes.
use crate::reference::Reference;
use anyhow::Result;
use std::io::Write;

const HEADER: &str = r#"##fileformat=VCFv4.2
##source=HitSV-rs
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=BND_TYPE,Number=1,Type=String,Description="Breakend type">
##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Difference in length between REF and ALT alleles">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position in the HitSV representation">
##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise breakpoints or SV length">
##INFO=<ID=VNTR,Number=0,Type=Flag,Description="Called by the VNTR assembler">
##INFO=<ID=VNTR_DepthLow,Number=0,Type=Flag,Description="Low depth at the VNTR">
##INFO=<ID=CONTIG,Number=1,Type=String,Description="Assembled contig">
##INFO=<ID=CIGAR,Number=1,Type=String,Description="Contig alignment CIGAR">
##INFO=<ID=SIGNAL_REGION,Number=1,Type=String,Description="Zero-based signal region">
##INFO=<ID=CONTIG_POSITION,Number=1,Type=String,Description="Zero-based contig alignment start">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=SR,Number=3,Type=Integer,Description="Reference, alternate and unassigned short reads">
##FORMAT=<ID=LR,Number=3,Type=Integer,Description="Reference, alternate and unassigned long reads">
##FORMAT=<ID=SL,Number=1,Type=Integer,Description="Length suggested by the assembler">
##FORMAT=<ID=IF,Number=5,Type=Integer,Description="Region ID, haplotype index and count, variant index and count">
##FILTER=<ID=DR_not_support,Description="Long deletion lacking discordant pair support">
##FILTER=<ID=LOW_QUAL,Description="Low quality">
##FILTER=<ID=SR_Imbalance,Description="Short-read heterozygote with at least twice as many REF as ALT votes and a four-standard-deviation REF excess">
##ALT=<ID=DEL,Description="Deletion">
##ALT=<ID=INV,Description="Inversion">
##ALT=<ID=INS,Description="Insertion">
##ALT=<ID=SNP,Description="Single base substitution">
##ALT=<ID=BND,Description="Breakend">
"#;

/// Use the input dictionary order. The optional declaration is the only
/// header difference when candidate annotation is disabled.
pub(super) fn calls(out: &mut dyn Write, dict: &[(String, usize)], annotate: bool) -> Result<()> {
    out.write_all(HEADER.as_bytes())?;
    if annotate {
        writeln!(
            out,
            "##INFO=<ID=HITSV_CAND,Number=1,Type=String,Description=\"Candidate DUP or INV inferred from local sequence after calling\">"
        )?;
    }
    for (name, len) in dict {
        writeln!(out, "##contig=<ID={name},length={len}>")?;
    }
    writeln!(
        out,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample"
    )?;
    Ok(())
}

pub(crate) fn forced(genome: &Reference, sample: usize, out: &mut dyn Write) -> Result<()> {
    writeln!(out, "##fileformat=VCFv4.2")?;
    for (name, len) in genome.sequences() {
        writeln!(out, "##contig=<ID={name},length={len}>")?;
    }
    writeln!(
        out,
        r#"##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Structural variant type">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Signed allele length change">
##INFO=<ID=METHOD,Number=1,Type=String,Description="HAP haplotype alignment, DR distant pairs or UNRESOLVED">
##INFO=<ID=VNTR,Number=0,Type=Flag,Description="Breakpoint overlaps a local repeat window">
##FILTER=<ID=NoCall,Description="Insufficient evidence for genotyping">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=SR,Number=3,Type=Integer,Description="Reference or competing, alternate and unresolved reads or pairs">"#
    )?;
    writeln!(
        out,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample_{sample}"
    )?;
    Ok(())
}
