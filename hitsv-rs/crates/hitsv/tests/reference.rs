//! Query both forms of a real faidx index. The expected bases are generated
//! before wrapping lines, independently of the reader and the BGZF layout.
use anyhow::Result;
use hitsv::reference::Reference;
use rust_htslib::bgzf;
use std::{fs, io::Write, thread};

#[test]
fn indexed_slices_match_unwrapped_sequence() -> Result<()> {
    let bases: Vec<u8> = (0..340_037)
        .map(|i| b"aCGTNRYtcga"[(i * 23 + i / 133) % 11])
        .collect();
    for eol in ["\n", "\r\n"] {
        let mut bytes = format!(">first{eol}ACGT{eol}>test extra{eol}").into_bytes();
        for line in bases.chunks(60) {
            bytes.extend(line);
            bytes.extend_from_slice(eol.as_bytes());
        }
        let dir = tempfile::tempdir()?;
        for compressed in [false, true] {
            let path = dir
                .path()
                .join(if compressed { "ref.fa.gz" } else { "ref.fa" });
            if compressed {
                let mut writer = bgzf::Writer::from_path(&path)?;
                writer.write_all(&bytes)?;
                writer.flush()?;
            } else {
                fs::write(&path, &bytes)?;
            }
            let reference = Reference::open(&path)?;
            assert_eq!(reference.region("first")?, b"ACGT");
            assert_eq!(reference.region("test")?, bases);
            assert_eq!(reference.fetch("test", 60..60)?, b"");
            assert!(reference.fetch("test", 0..bases.len() + 1).is_err());
            // Cover line and block boundaries, the partial last line, and
            // simultaneous small and streaming queries on a shared handle.
            thread::scope(|s| {
                for i in 0..3 {
                    let r = &reference;
                    let expected = &bases;
                    s.spawn(move || {
                        for start in [
                            0,
                            59,
                            60,
                            61,
                            62_991,
                            64_100,
                            126_300,
                            277_481,
                            expected.len() - 1,
                        ] {
                            for len in [1, 60, 3_400, 65_536, 79_000] {
                                let lo = (start + i).min(expected.len());
                                let range = lo..(lo + len).min(expected.len());
                                assert_eq!(
                                    r.fetch("test", range.clone()).unwrap(),
                                    expected[range]
                                );
                            }
                        }
                    });
                }
            });
        }
    }
    Ok(())
}

#[test]
fn malformed_indexes_and_damaged_blocks_fail_cleanly() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("ref.fa.gz");
    let gzi = dir.path().join("ref.fa.gz.gzi");
    let fai = dir.path().join("ref.fa.gz.fai");
    {
        let mut writer = bgzf::Writer::from_path(&path)?;
        writer.write_all(b">chr1\n")?;
        writer.write_all(&vec![b'A'; 100_000])?;
        writer.write_all(b"\n")?;
        writer.flush()?;
    }
    let _ = Reference::open(&path)?;
    let original = fs::read(&gzi)?;
    let mut bad = original.clone();
    bad[16..24].copy_from_slice(&65_537_u64.to_le_bytes());
    fs::write(&gzi, bad)?;
    assert!(Reference::open(&path).is_err());
    fs::write(&gzi, &original[..8])?;
    assert!(Reference::open(&path).is_err());
    fs::write(&gzi, &original)?;
    let mut data = fs::read(&path)?;
    let second = u64::from_le_bytes(original[8..16].try_into()?) as usize;
    data[second - 8] ^= 1; // Corrupt the first member's CRC.
    fs::write(&path, data)?;
    let r = Reference::open(&path)?;
    for _ in 0..2 {
        assert!(r.fetch("chr1", 0..200).is_err());
    }
    fs::write(fai, b"chr1\t100000000000\t6\t100000\t100001\n")?;
    assert!(Reference::open(&path).is_err());
    Ok(())
}

#[test]
fn missing_row_separator_cannot_remove_a_base() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("bad.fa");
    fs::write(&path, b">x\nACGTATGCA\n")?;
    fs::write(dir.path().join("bad.fa.fai"), b"x\t8\t3\t4\t5\n")?;
    assert!(Reference::open(&path)?.fetch("x", 0..8).is_err());
    Ok(())
}
