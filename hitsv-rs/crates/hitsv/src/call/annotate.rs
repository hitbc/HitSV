//! Pass only verified single-contig evidence to the independent annotator.
use super::variant::{Contig, Variant, VariantKind};
use hitsv_annotation::{Candidate, Evidence, Gap, assembled_copy, classify, inverted_gaps};
use rustc_hash::FxHashMap;
use std::sync::Arc;

/// Annotate literal alleles first, then check evidence on shared
/// assemblies. Assembly identity matters because two unrelated gaps at
/// a similar coordinate do not establish a single inverted haplotype.
pub(super) fn apply(genome: &[u8], calls: &mut [Variant], min: usize) {
    let mut by_contig: FxHashMap<*const Contig, Vec<usize>> = FxHashMap::default();
    for (id, v) in calls.iter_mut().enumerate() {
        if v.imprecise || matches!(v.kind, VariantKind::Bnd(_)) {
            continue;
        }
        if v.reference.len().max(v.alternate.len()) >= min {
            match classify(genome, v.pos, &v.reference, &v.alternate, min) {
                Evidence::Candidate(c) => v.candidate = Some(c),
                Evidence::ReferenceMismatch => {
                    tracing::warn!(pos = v.pos + 1, "reference mismatch in annotation")
                }
                _ => {}
            }
        }
        if matches!(v.kind, VariantKind::Del | VariantKind::Ins)
            && let Some(c) = &v.contig
        {
            // The Arc is kept alive for the entire pass. Equal local phase
            // labels alone do not imply that two assemblies are the same.
            by_contig.entry(Arc::as_ptr(c)).or_default().push(id);
        }
    }
    for ids in by_contig.values() {
        let first = &calls[ids[0]];
        if ids.len() == 1
            && (first.kind != VariantKind::Ins
                || first.alternate.len() <= min
                || first.candidate.is_some())
        {
            continue;
        }
        let c = Arc::clone(first.contig.as_ref().unwrap());
        let mut mapping = FxHashMap::default();
        for &id in ids {
            let v = &calls[id];
            if v.reference[0] != v.alternate[0]
                || genome.get(v.pos..v.pos + v.reference.len()) != Some(v.reference.as_slice())
            {
                continue;
            }
            mapping.insert(
                (v.pos + 1, v.reference.len() - 1, v.alternate.len() - 1),
                id,
            );
        }
        let (mut t, mut q) = (c.start, 0);
        let mut gaps = vec![];
        for (i, run) in c.path.0.iter().enumerate() {
            if !run.paired()
                && let Some(&record) = mapping.get(&(t, run.target(), run.query()))
                && c.bases.get(q..q + run.query()) == Some(&calls[record].alternate[1..])
            {
                let gap = Gap {
                    record,
                    target: t,
                    query: q,
                    removed: run.target(),
                    inserted: run.query(),
                };
                if gap.inserted >= min && calls[record].candidate.is_none() {
                    let before = c.path.0[..i]
                        .iter()
                        .rev()
                        .take_while(|r| r.paired())
                        .map(|r| r.len)
                        .sum();
                    let after = c.path.0[i + 1..]
                        .iter()
                        .take_while(|r| r.paired())
                        .map(|r| r.len)
                        .sum();
                    if assembled_copy(genome, &c.bases, gap, [before, after], min) {
                        calls[record].candidate = Some(Candidate::Dup);
                    }
                }
                gaps.push(gap);
            }
            t += run.target();
            q += run.query();
        }
        for id in inverted_gaps(genome, &c.bases, &gaps, min) {
            calls[id].candidate = Some(Candidate::Inv);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        alignment::{Op, Path},
        dna::revcomp,
    };
    #[test]
    fn a_single_insertion_can_use_an_exact_copy_on_the_same_assembly() {
        let flank = b"ACTTCAGGAATATCCGTCCT";
        let ref_copy = b"TGCACAAGAGTATGTCAAGTGTGGTGTATTTGCTGACACCAGGATGTGGTTTG";
        let mut copy = ref_copy.to_vec();
        copy[0] = b'C';
        let reference = [flank.as_slice(), ref_copy.as_slice(), flank.as_slice()].concat();
        let mut path = Path::default();
        path.push(Op::Match, flank.len());
        path.push(Op::Ins, copy.len());
        path.push(Op::Diff, 1);
        path.push(Op::Match, copy.len() - 1 + flank.len());
        let bases = [flank.as_slice(), &copy, &copy, flank.as_slice()].concat();
        let pos = flank.len() - 1;
        let mut v = Variant::new(
            pos,
            vec![reference[pos]],
            bases[pos..=pos + copy.len()].to_vec(),
            (pos, pos + 1),
        );
        apply(&reference, std::slice::from_mut(&mut v), 50);
        assert_eq!(v.candidate, None);
        v.contig = Some(Arc::new(Contig {
            start: 0,
            bases,
            path,
        }));
        apply(&reference, std::slice::from_mut(&mut v), 50);
        assert_eq!(v.candidate, Some(Candidate::Dup));
        assert_eq!(v.kind, VariantKind::Ins);
        assert_eq!(&v.alternate[1..], &copy);
    }

    #[test]
    fn same_sequence_on_distinct_contigs_is_not_phasing() {
        let reference=b"TGGCTGTCCACTTGATCCATACTTCGTACCTCGGAGTGATATTCTGCTTACGGTAAAACAAATCGACTGCGTAGCGTATCTTCCGATGGAGATCTT";
        let (start, len) = (18, 60);
        let make = || {
            let mut seq = reference.to_vec();
            seq[start..start + len].copy_from_slice(&revcomp(&reference[start..start + len]));
            let mut path = Path::default();
            for (op, n) in [
                (Op::Match, start),
                (Op::Ins, len),
                (Op::Del, len),
                (Op::Match, seq.len() - start - len),
            ] {
                path.push(op, n);
            }
            Arc::new(Contig {
                start: 0,
                bases: seq,
                path,
            })
        };
        let c = make();
        let r = &reference[start - 1..start + len];
        let mut calls = [
            Variant::new(
                start - 1,
                r[..1].to_vec(),
                c.bases[start - 1..start + len].to_vec(),
                (0, reference.len()),
            ),
            Variant::new(start - 1, r.to_vec(), r[..1].to_vec(), (0, reference.len())),
        ];
        calls[0].contig = Some(c.clone());
        calls[1].contig = Some(make());
        apply(reference, &mut calls, 50);
        assert!(calls.iter().all(|v| v.candidate.is_none()));
        calls[1].contig = Some(c);
        apply(reference, &mut calls, 50);
        assert!(calls.iter().all(|v| v.candidate == Some(Candidate::Inv)));
        assert_eq!(calls[0].kind, VariantKind::Ins);
        assert_eq!(calls[1].kind, VariantKind::Del);
    }
}
