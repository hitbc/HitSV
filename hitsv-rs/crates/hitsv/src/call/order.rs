//! Final ordering and exact duplicate removal, before INFO annotation.
//! Segment overlaps can process the same reads twice. Never sum support
//! across segments or assume close positions encode the same allele.
use super::{quality::Filter, variant::Variant};

fn priority(v: &Variant) -> (bool, bool, usize, usize, usize) {
    let support = v
        .long
        .filter(|s| s.alternate > 0)
        .or(v.short)
        .unwrap_or_default();
    (
        v.filter() == Filter::Pass,
        !v.imprecise,
        support.alternate,
        support.reference,
        v.contig.as_ref().map_or(0, |c| c.bases.len()),
    )
}

pub(super) fn finish(calls: &mut Vec<Variant>) -> usize {
    // Stable order preserves dictionary, haplotype and caller order on ties.
    calls.sort_by_key(|v| v.pos);
    let mut written = 0;
    for i in 0..calls.len() {
        let v = &calls[i];
        let same = (0..written)
            .rev()
            .take_while(|&j| calls[j].pos == v.pos)
            .find(|&j| {
                calls[j].kind == v.kind && calls[j].length() == v.length() && calls[j].same(v)
            });
        if let Some(j) = same {
            if priority(v) > priority(&calls[j]) {
                calls.swap(i, j)
            }
        } else {
            calls.swap(i, written);
            written += 1;
        }
    }
    let removed = calls.len() - written;
    calls.truncate(written);
    removed
}

#[cfg(test)]
mod tests {
    use super::super::variant::Support;
    use super::*;

    #[test]
    fn overlapping_segments_keep_support_once_with_distinct_alleles() {
        let make = |pos, base, alt, pass| {
            let mut v = Variant::new(pos, vec![b'A'], vec![base; 61], (pos, pos + 400));
            v.long = Some(Support {
                alternate: alt,
                ..Support::default()
            });
            v.dr_pass = pass;
            v
        };
        let mut calls = vec![
            make(105, b'G', 5, true),
            make(99, b'T', 1, true),
            make(99, b'C', 8, true),
            make(99, b'T', 9, false),
            make(99, b'T', 3, true),
            make(97, b'T', 4, true),
        ];
        assert_eq!(finish(&mut calls), 2);
        assert_eq!(
            calls.iter().map(|v| v.pos).collect::<Vec<_>>(),
            [97, 99, 99, 105]
        );
        assert_eq!(calls[1].long.unwrap().alternate, 3);
        assert_eq!(calls[2].alternate[0], b'C');
    }
    #[test]
    fn symbolic_alleles_with_distinct_lengths_are_not_duplicates() {
        let mut a = Variant::new(200, vec![b'A'], b"<INS>".to_vec(), (100, 300));
        a.imprecise = true;
        a.suggested = 500;
        let mut b = a.clone();
        b.suggested = 700;
        assert_eq!(finish(&mut vec![a, b]), 0);
    }
}
