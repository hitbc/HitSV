//! Single-thread microbenchmarks, with the pre-lookup loops as controls.
//! Run with cargo bench -p hitsv --bench dna. Times are per input base.
use hitsv::dna::{self, Generator};
use rust_htslib::bam::Record;
use std::{hint::black_box, time::Instant};

fn previous_complement(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        b'K' => b'M',
        b'M' => b'K',
        c @ (b'W' | b'S') => c,
        _ => b'N',
    }
}

fn previous_words(seq: &[u8], k: usize) -> impl Iterator<Item = (usize, u64)> + '_ {
    let mask = u64::MAX >> (64 - 2 * k);
    let (mut key, mut matched) = (0u64, 0);
    seq.iter().enumerate().filter_map(move |(i, &b)| {
        let code = match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                matched = 0;
                key = 0;
                return None;
            }
        };
        key = (key << 2 | code) & mask;
        matched += 1;
        (matched >= k).then(|| (i + 1 - k, key))
    })
}

fn previous_words40(seq: &[u8]) -> impl Iterator<Item = (usize, u128)> + '_ {
    let (mut key, mut matched) = (0u128, 0);
    seq.iter().enumerate().filter_map(move |(i, &b)| {
        let code = match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                matched = 0;
                return None;
            }
        };
        key = ((key << 2) | code) & ((1 << 80) - 1);
        matched += 1;
        (matched >= 40).then(|| (i + 1 - 40, key))
    })
}

fn report(name: &str, len: usize, mut before: impl FnMut(), mut after: impl FnMut()) {
    let reps = (1_000_000 / len).max(1);
    let time = |f: &mut dyn FnMut()| {
        let t = Instant::now();
        for _ in 0..reps {
            f();
        }
        t.elapsed().as_nanos() as f64 / (len * reps) as f64
    };
    before();
    after();
    let mut old = [0.0; 9];
    let mut new = old;
    for i in 0..old.len() {
        if i % 2 == 0 {
            old[i] = time(&mut before);
            new[i] = time(&mut after);
        } else {
            new[i] = time(&mut after);
            old[i] = time(&mut before);
        }
    }
    old.sort_by(f64::total_cmp);
    new.sort_by(f64::total_cmp);
    println!(
        "{name}\t{len}\t{:.4}\t{:.4}\t{:.3}",
        old[4],
        new[4],
        old[4] / new[4]
    );
}

fn main() {
    println!("operation\tbp\tbefore_ns_per_base\tafter_ns_per_base\tspeedup");
    let mut rng = Generator(5412);
    for len in [151, 16384] {
        let seq: Vec<_> = (0..len)
            .map(|i| {
                if i % 257 == 108 {
                    b'N'
                } else {
                    b"ACGT"[(rng.advance() >> 21) as usize & 3]
                }
            })
            .collect();
        let mut rec = Record::new();
        rec.set(b"bench", None, &seq, &vec![30; len]);
        let (mut old, mut new) = (Vec::with_capacity(len), Vec::with_capacity(len));
        let unpack = |dst: &mut Vec<u8>| {
            let read = black_box(rec.seq());
            dst.clear();
            dst.extend((0..read.len()).map(|i| read[i]));
            black_box(dst);
        };
        let pairs = |dst: &mut Vec<u8>| {
            dst.clear();
            dna::append_bam(black_box(rec.seq()), dst);
            black_box(dst);
        };
        unpack(&mut old);
        pairs(&mut new);
        assert_eq!(old, new);
        report("bam", len, || unpack(&mut old), || pairs(&mut new));
        let reverse = |x: &[u8]| {
            x.iter()
                .rev()
                .map(|&b| previous_complement(b))
                .collect::<Vec<_>>()
        };
        assert_eq!(reverse(&seq), dna::revcomp(&seq));
        report(
            "revcomp",
            len,
            || {
                black_box(reverse(black_box(&seq)));
            },
            || {
                black_box(dna::revcomp(black_box(&seq)));
            },
        );
        old.clone_from(&seq);
        new.clone_from(&seq);
        report(
            "owned_revcomp",
            len,
            || {
                old = reverse(black_box(&old));
                black_box(&old);
            },
            || {
                dna::revcomp_in_place(black_box(&mut new));
                black_box(&new);
            },
        );
        assert_eq!(old, new);
        assert!(previous_words(&seq, 20).eq(dna::words(&seq, 20)));
        assert!(previous_words40(&seq).eq(dna::words40(&seq)));
        report(
            "word20",
            len,
            || {
                black_box(previous_words(black_box(&seq), 20).fold(0, |x, (_, y)| x ^ y));
            },
            || {
                black_box(dna::words(black_box(&seq), 20).fold(0, |x, (_, y)| x ^ y));
            },
        );
        report(
            "word40",
            len,
            || {
                black_box(previous_words40(black_box(&seq)).fold(0, |x, (_, y)| x ^ y));
            },
            || {
                black_box(dna::words40(black_box(&seq)).fold(0, |x, (_, y)| x ^ y));
            },
        );
    }
}
