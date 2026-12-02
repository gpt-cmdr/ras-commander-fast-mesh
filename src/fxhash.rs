//! A fast, non-cryptographic hasher for the mesher's internal maps (the
//! multiply-rotate hash of rustc's `FxHasher`). The standard `RandomState`
//! (SipHash with a per-process random key) cost a large share of the meshing
//! time on the integer keys used here.
//!
//! Outputs never depend on a map's iteration order: with `RandomState` that
//! order already changed from process to process, and every place that iterates
//! a map either sorts the result or folds it in an order-independent way. So
//! swapping the hasher changes no decision and no output.

use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};

const K: u64 = 0xf135_7aea_2e62_a9c5;

/// `FxHasher`: `h = (h.rotl(5) ^ word) * K` per word; the final value is
/// rotated so the high (better mixed) bits reach hashbrown's bucket index.
#[derive(Default, Clone, Copy)]
pub struct FxHasher {
    hash: u64,
}

impl FxHasher {
    #[inline]
    fn add(&mut self, w: u64) {
        self.hash = (self.hash.rotate_left(5) ^ w).wrapping_mul(K);
    }
}

impl Hasher for FxHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let (words, rest) = bytes.as_chunks::<8>();
        for c in words {
            self.add(u64::from_le_bytes(*c));
        }
        if !rest.is_empty() {
            let mut b = [0u8; 8];
            b[..rest.len()].copy_from_slice(rest);
            self.add(u64::from_le_bytes(b));
        }
    }
    #[inline]
    fn write_u8(&mut self, i: u8) {
        self.add(i as u64);
    }
    #[inline]
    fn write_u16(&mut self, i: u16) {
        self.add(i as u64);
    }
    #[inline]
    fn write_u32(&mut self, i: u32) {
        self.add(i as u64);
    }
    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.add(i);
    }
    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.add(i as u64);
    }
    #[inline]
    fn write_i64(&mut self, i: i64) {
        self.add(i as u64);
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.hash.rotate_left(26)
    }
}

pub type FxBuild = BuildHasherDefault<FxHasher>;
pub type FxHashMap<K, V> = HashMap<K, V, FxBuild>;
pub type FxHashSet<K> = HashSet<K, FxBuild>;

/// An empty map with room for `n` entries.
pub fn map_with_capacity<K, V>(n: usize) -> FxHashMap<K, V> {
    HashMap::with_capacity_and_hasher(n, FxBuild::default())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn distinct_keys_hash_apart_and_lookups_work() {
        let mut m: FxHashMap<(u32, u32), u32> = FxHashMap::default();
        for a in 0..300u32 {
            for b in 0..300u32 {
                m.insert((a, b), a * 1000 + b);
            }
        }
        assert_eq!(m.len(), 90_000);
        assert_eq!(m[&(17, 299)], 17_299);
        let s: FxHashSet<(u64, u64)> = [(1, 2), (2, 1), (1, 2)].into_iter().collect();
        assert_eq!(s.len(), 2);
    }
}
