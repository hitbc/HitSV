//! Reuse identical score-only DP calls within one chromosome. The short-read
//! mismatch shortcut runs before this cache and still uses each read's quality.
//! Only the fixed genotyping preset reaches this layer.
use rustc_hash::FxHasher;
use std::hash::Hasher;

const SLOTS: usize = 8192;
const MAX_LEN: usize = 192;

#[derive(Default)]
pub(super) struct Scores {
    slots: Vec<Entry>,
    pub requests: u64,
    pub hits: u64,
}

struct Entry {
    words: [u8; MAX_LEN * 2],
    len: u8,
    score: i32,
}

impl Entry {
    fn empty() -> Self {
        Self {
            words: [0; MAX_LEN * 2],
            len: 0,
            score: 0,
        }
    }
}

impl Scores {
    /// Route equal-length read pairs to a bounded, direct-mapped table. A
    /// hash collision evicts an entry, but can never supply a different score.
    pub fn slot(query: &[u8], target: &[u8]) -> Option<usize> {
        if query.len() != target.len() || !(1..=MAX_LEN).contains(&query.len()) {
            return None;
        }
        let mut hash = FxHasher::default();
        hash.write(query);
        hash.write(target);
        Some(hash.finish() as usize & (SLOTS - 1))
    }

    pub fn get(&mut self, slot: usize, query: &[u8], target: &[u8]) -> Option<i32> {
        self.requests += 1;
        let entry = self.slots.get(slot)?;
        let n = query.len();
        if entry.len as usize == n && &entry.words[..n] == query && &entry.words[n..2 * n] == target
        {
            self.hits += 1;
            Some(entry.score)
        } else {
            None
        }
    }

    pub fn put(&mut self, slot: usize, query: &[u8], target: &[u8], score: i32) {
        if self.slots.is_empty() {
            self.slots.resize_with(SLOTS, Entry::empty);
        }
        let entry = &mut self.slots[slot];
        let n = query.len();
        entry.len = n as u8;
        entry.words[..n].copy_from_slice(query);
        entry.words[n..2 * n].copy_from_slice(target);
        entry.score = score;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn collisions_and_lengths_are_checked_before_reuse() {
        let mut memo = Scores::default();
        let slot = Scores::slot(b"ACGA", b"AACG").unwrap();
        assert_eq!(memo.get(slot, b"ACGA", b"AACG"), None);
        memo.put(slot, b"ACGA", b"AACG", 4);
        assert_eq!(memo.get(slot, b"ACGA", b"AACG"), Some(4));
        assert_eq!(memo.get(slot, b"ACGA", b"AACC"), None);
        assert_eq!(memo.get(slot, b"ACGC", b"AACG"), None);
        assert_eq!(memo.get(slot, b"AC", b"GA"), None);
        memo.put(slot, b"ACGC", b"AACG", 0);
        assert_eq!(memo.get(slot, b"ACGA", b"AACG"), None);
        assert_eq!(memo.get(slot, b"ACGC", b"AACG"), Some(0));
        assert!(Scores::slot(b"A", b"AA").is_none());
        assert!(Scores::slot(b"", b"").is_none());
        assert!(Scores::slot(&[b'T'; 193], &[b'T'; 193]).is_none());
    }
}
