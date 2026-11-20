//! Hash maps for keys that are already numbers, such as grid cells and star identities, with a
//! multiply-rotate hash in place of the standard library's SipHash.
//!
//! The word-mixing step is that of the "Fx hash" of Firefox and of the Rust compiler's `rustc-hash`
//! crate, version 1.x, which has no paper (see docs/references.md). Each 64-bit word of a key is
//! mixed in as
//! `h = (h.rotate_left(5) ^ word) * K`, wrapping. Byte strings are read as little-endian words,
//! the last one padded with zeros.

use std::hash::{BuildHasherDefault, Hasher};

#[derive(Default, Clone, Copy)]
pub(crate) struct Mix(u64);

impl Mix {
    fn add(&mut self, word: u64) {
        // K, the 64-bit multiplier of `rustc-hash` 1.1's FxHasher; see docs/references.md.
        self.0 = (self.0.rotate_left(5) ^ word).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
}

impl Hasher for Mix {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for chunk in bytes.chunks(8) {
            let mut word = [0u8; 8];
            word[..chunk.len()].copy_from_slice(chunk);
            self.add(u64::from_le_bytes(word));
        }
    }
    fn write_u32(&mut self, v: u32) {
        self.add(u64::from(v));
    }
    fn write_u64(&mut self, v: u64) {
        self.add(v);
    }
    fn write_i64(&mut self, v: i64) {
        self.add(v as u64);
    }
    fn write_usize(&mut self, v: usize) {
        self.add(v as u64);
    }
}

pub(crate) type Map<K, V> = std::collections::HashMap<K, V, BuildHasherDefault<Mix>>;
