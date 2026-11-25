//! Format 3 stores patterns in order of shape key, sky cell, and star numbers.
//!
//! Each little-endian entry occupies [`ENTRY_BYTES`] bytes. It starts with four 32-bit star
//! numbers, then one byte for each of the five edge ratios: where the ratio falls within its key
//! bin, in 256 steps ([`residual`]). Next come the first star's nested HEALPix cell at nside
//! [`CELL_NSIDE`] and the largest edge as an `f32`. The directory lists distinct keys in
//! ascending order and records the position of the first entry for each key.
//!
//! A lookup uses binary search for each key in the tolerance window (Knuth 1998, *The Art of
//! Computer Programming* vol. 3, 2nd ed., §6.2.1). If the window contains more keys than the
//! directory, the lookup scans the directory. It skips an entry if any stored ratio differs from
//! the corresponding image ratio by more than the tolerance plus two steps. The remaining
//! candidates undergo the same exact shape test as in format 2. Both formats return the same
//! matches.
//!
//! Sorting the patterns instead of hashing them is a Fayde choice. A shape key can have hundreds
//! of patterns: sorting keeps them together and avoids the empty slots that fill two thirds of
//! the hash table.

use std::{ops::Range, sync::Arc};

use fayde_core::UnitVector;

use crate::{
    healpix::Healpix,
    map::MappedFile,
    pattern::{angle, edge_shape, key, key_digits, residual, KeyWindow, Shape},
    region::Region,
    PatternMatch, StarTable,
};

/// Size of one encoded entry in bytes.
pub(crate) const ENTRY_BYTES: usize = 27;
/// HEALPix resolution for the first star's cell (12,288 cells about 1.8° across).
pub(crate) const CELL_NSIDE: u32 = 32;
/// Maximum number of stars addressable with 32-bit star numbers. Narrow tiers need more than
/// 2^24: an all-sky tier at 0.354° holds 17.6 million stars.
pub(crate) const MAX_STARS: usize = u32::MAX as usize;
/// Directory header size in bytes. The fields are the key count (`u64`), cell nside (`u32`),
/// and entry size in bytes (`u32`).
pub(crate) const DIRECTORY_HEAD: usize = 16;

/// Sort order by shape key, sky cell, and star numbers.
pub(crate) type Order = (u64, u16, [u32; 4]);

/// One stored pattern with its key.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Entry {
    pub(crate) key: u64,
    pub(crate) cell: u16,
    pub(crate) stars: [u32; 4],
    pub(crate) resid: [u8; 5],
    pub(crate) largest: f32,
}

impl Entry {
    /// Computes an entry from the four star vectors in stored order. `largest` is the largest
    /// edge from the pattern table.
    pub(crate) fn new(stars: [u32; 4], largest: f32, vecs: &[[f64; 3]; 4], bins: u32) -> Self {
        let shape = edge_shape(vecs, angle);
        let cells = Healpix::new(CELL_NSIDE).expect("nside is a power of two");
        Self {
            key: key(&shape.ratios, bins),
            cell: cells.pixel(UnitVector(vecs[0])) as u16,
            stars,
            resid: shape.ratios.map(|r| residual(r, bins)),
            largest,
        }
    }

    /// Returns the fields that determine the entry's sort order.
    pub(crate) fn order(&self) -> Order {
        (self.key, self.cell, self.stars)
    }

    pub(crate) fn encode(&self) -> [u8; ENTRY_BYTES] {
        let mut b = [0u8; ENTRY_BYTES];
        for (i, s) in self.stars.iter().enumerate() {
            b[4 * i..4 * i + 4].copy_from_slice(&s.to_le_bytes());
        }
        b[16..21].copy_from_slice(&self.resid);
        b[21..23].copy_from_slice(&self.cell.to_le_bytes());
        b[23..27].copy_from_slice(&self.largest.to_le_bytes());
        b
    }

    pub(crate) fn decode(b: &[u8; ENTRY_BYTES], key: u64) -> Self {
        let star =
            |i: usize| u32::from_le_bytes([b[4 * i], b[4 * i + 1], b[4 * i + 2], b[4 * i + 3]]);
        Self {
            key,
            cell: u16::from_le_bytes([b[21], b[22]]),
            stars: [star(0), star(1), star(2), star(3)],
            resid: [b[16], b[17], b[18], b[19], b[20]],
            largest: f32::from_le_bytes([b[23], b[24], b[25], b[26]]),
        }
    }
}

/// Index file bytes in memory or in a memory map.
#[derive(Clone)]
pub(crate) enum Source {
    Owned(Arc<[u8]>),
    Mapped(Arc<MappedFile>),
}

impl Source {
    pub(crate) fn bytes(&self) -> &[u8] {
        match self {
            Self::Owned(b) => b,
            Self::Mapped(m) => m.bytes(),
        }
    }
}

fn u64_at(b: &[u8], at: usize) -> u64 {
    u64::from_le_bytes(b[at..at + 8].try_into().expect("8 bytes"))
}

/// Sorted pattern entries and their key directory in a format 3 index.
#[derive(Clone)]
pub struct SortedPatterns {
    source: Source,
    entries: Range<usize>,
    keys: Range<usize>,
    starts: Range<usize>,
}

impl std::fmt::Debug for SortedPatterns {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("SortedPatterns")
            .field("len", &self.len())
            .field("key_count", &self.key_count())
            .field("mapped", &matches!(self.source, Source::Mapped(_)))
            .finish()
    }
}

impl PartialEq for SortedPatterns {
    fn eq(&self, other: &Self) -> bool {
        let (a, b) = (self.source.bytes(), other.source.bytes());
        a[self.entries.clone()] == b[other.entries.clone()]
            && a[self.keys.clone()] == b[other.keys.clone()]
            && a[self.starts.clone()] == b[other.starts.clone()]
    }
}

impl SortedPatterns {
    /// Opens the `entries` and `directory` ranges in `source` and checks their layout.
    /// Use [`Self::check`] to validate their contents.
    pub(crate) fn new(
        source: Source,
        entries: Range<usize>,
        directory: Range<usize>,
    ) -> Result<Self, String> {
        let bytes = source.bytes();
        if entries.end > bytes.len() || directory.end > bytes.len() {
            return Err("pattern sections outside the file".into());
        }
        if entries.len() % ENTRY_BYTES != 0 {
            return Err("pattern entries are not a whole number of entries".into());
        }
        if directory.len() < DIRECTORY_HEAD {
            return Err("key directory truncated".into());
        }
        let head = &bytes[directory.start..directory.start + DIRECTORY_HEAD];
        let key_count = u64::from_le_bytes(head[..8].try_into().expect("8 bytes"));
        let nside = u32::from_le_bytes(head[8..12].try_into().expect("4 bytes"));
        let entry_bytes = u32::from_le_bytes(head[12..16].try_into().expect("4 bytes"));
        if nside != CELL_NSIDE || entry_bytes as usize != ENTRY_BYTES {
            return Err(format!(
                "pattern entries of {entry_bytes} bytes with cells at nside {nside}; this build \
                 reads {ENTRY_BYTES} bytes at nside {CELL_NSIDE}"
            ));
        }
        let key_count = usize::try_from(key_count)
            .ok()
            .filter(|&k| Some(directory.len()) == k.checked_mul(16).and_then(|n| n.checked_add(24)))
            .ok_or("key directory has the wrong length")?;
        let keys_at = directory.start + DIRECTORY_HEAD;
        let starts_at = keys_at + 8 * key_count;
        let store = Self {
            source,
            entries,
            keys: keys_at..starts_at,
            starts: starts_at..directory.end,
        };
        if store.start(0) != 0 || store.start(key_count) != store.len() as u64 {
            return Err("key directory disagrees with the entry count".into());
        }
        Ok(store)
    }

    /// Returns the number of patterns.
    pub fn len(&self) -> usize {
        self.entries.len() / ENTRY_BYTES
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Returns the number of distinct shape keys.
    pub fn key_count(&self) -> usize {
        self.keys.len() / 8
    }

    pub(crate) fn mapped_file(&self) -> Option<&MappedFile> {
        match &self.source {
            Source::Mapped(m) => Some(m),
            Source::Owned(_) => None,
        }
    }

    fn key_at(&self, i: usize) -> u64 {
        u64_at(self.source.bytes(), self.keys.start + 8 * i)
    }

    fn start(&self, i: usize) -> u64 {
        u64_at(self.source.bytes(), self.starts.start + 8 * i)
    }

    /// Returns the entry range for directory key `i`, clamped to the store bounds.
    fn range(&self, i: usize) -> Range<usize> {
        let n = self.len() as u64;
        let (a, b) = (self.start(i).min(n), self.start(i + 1).min(n));
        a as usize..b.max(a) as usize
    }

    fn entry_bytes(&self, j: usize) -> &[u8; ENTRY_BYTES] {
        let at = self.entries.start + j * ENTRY_BYTES;
        self.source.bytes()[at..at + ENTRY_BYTES]
            .try_into()
            .expect("ENTRY_BYTES bytes")
    }

    /// Finds the position of `key` in the directory.
    fn find(&self, key: u64) -> Option<usize> {
        let (mut lo, mut hi) = (0, self.key_count());
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            match self.key_at(mid).cmp(&key) {
                std::cmp::Ordering::Less => lo = mid + 1,
                std::cmp::Ordering::Greater => hi = mid,
                std::cmp::Ordering::Equal => return Some(mid),
            }
        }
        None
    }

    /// Iterates over all entries in store order.
    pub(crate) fn entries(&self) -> impl Iterator<Item = Entry> + '_ {
        (0..self.key_count()).flat_map(move |i| {
            let key = self.key_at(i);
            self.range(i)
                .map(move |j| Entry::decode(self.entry_bytes(j), key))
        })
    }

    /// Checks that keys, starting positions, and entries increase strictly in their respective
    /// orders. Checks each cell against the grid at [`CELL_NSIDE`] and each star number against
    /// `star_count`.
    pub(crate) fn check(&self, star_count: usize) -> Result<(), String> {
        let cells = Healpix::new(CELL_NSIDE)
            .expect("nside is a power of two")
            .npix();
        for i in 0..self.key_count() {
            if i > 0 && self.key_at(i) <= self.key_at(i - 1) {
                return Err("key directory is not in increasing order".into());
            }
            if self.start(i + 1) <= self.start(i) {
                return Err("key directory lists a key with no entries".into());
            }
        }
        let mut previous: Option<Entry> = None;
        for e in self.entries() {
            if e.stars.iter().any(|&s| s as usize >= star_count) {
                return Err("pattern refers to a star outside the star table".into());
            }
            if u64::from(e.cell) >= cells {
                return Err("pattern entry has a sky cell outside the grid".into());
            }
            if previous.is_some_and(|p| p.order() >= e.order()) {
                return Err("pattern entries are not in store order".into());
            }
            previous = Some(e);
        }
        Ok(())
    }

    /// Returns matches in order of increasing ratio error. All five ratios must lie within `tol`
    /// of their counterparts in `shape`. If supplied, `largest_range` also filters the stored
    /// largest edge. With a `region`, the lookup tests only patterns whose first star lies in a
    /// candidate cell. All four stars must lie within the region. Returns `None` if `cancelled`
    /// signals cancellation.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn lookup(
        &self,
        stars: StarTable<'_>,
        bins: u32,
        shape: &Shape,
        tol: f64,
        largest_range: Option<(f64, f64)>,
        region: Option<&Region>,
        mut cancelled: impl FnMut() -> bool,
    ) -> Option<Vec<PatternMatch>> {
        if cancelled() {
            return None;
        }
        let window = KeyWindow::new(&shape.ratios, tol, bins);
        let scan = window.len() > self.key_count() as u64;
        let mut visit = Visit {
            stars,
            shape,
            tol,
            bins: f64::from(bins),
            // Two steps of 1 / (256 bins): one for the rounding down, one for floating point.
            reach: tol + 2.0 / (256.0 * f64::from(bins)),
            largest_range,
            region,
            out: Vec::new(),
            work: 0,
            cancelled,
        };
        if scan {
            for i in 0..self.key_count() {
                if visit.stop() {
                    return None;
                }
                let key = self.key_at(i);
                if window.contains_key(key) && !self.visit(i, key, &mut visit) {
                    return None;
                }
            }
        } else {
            for key in window.keys() {
                if visit.stop() {
                    return None;
                }
                if let Some(i) = self.find(key) {
                    if !self.visit(i, key, &mut visit) {
                        return None;
                    }
                }
            }
        }
        if (visit.cancelled)() {
            return None;
        }
        let mut out = visit.out;
        out.sort_unstable_by(|a, b| {
            a.ratio_error
                .total_cmp(&b.ratio_error)
                .then(a.stars.cmp(&b.stars))
        });
        (!(visit.cancelled)()).then_some(out)
    }

    /// Returns the cell number of the first star in entry `j`.
    fn cell_at(&self, j: usize) -> u16 {
        let b = self.entry_bytes(j);
        u16::from_le_bytes([b[21], b[22]])
    }

    /// Searches `within` for the first entry with a cell number of at least `cell`.
    /// Returns its index or `within.end` if all cell numbers in the range are smaller.
    fn first_cell_from(&self, within: Range<usize>, cell: u16) -> usize {
        let (mut lo, mut hi) = (within.start, within.end);
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if self.cell_at(mid) < cell {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        lo
    }

    /// Tests entries for directory key `i`. With a region, searches the sorted cell numbers
    /// and tests only entries whose first star lies in a candidate cell. Returns `false`
    /// on cancellation.
    fn visit<C: FnMut() -> bool>(&self, i: usize, key: u64, v: &mut Visit<'_, C>) -> bool {
        let all = self.range(i);
        let Some(region) = v.region else {
            return self.visit_entries(all, key, v);
        };
        // A key's entries are ordered by cell, so each range of cells is one run of entries.
        let (mut at, end) = (all.start, all.end);
        for cells in region.cells() {
            if at >= end || self.cell_at(end - 1) < cells.start {
                break;
            }
            if self.cell_at(at) >= cells.end {
                continue;
            }
            let from = self.first_cell_from(at..end, cells.start);
            let to = self.first_cell_from(from..end, cells.end);
            if !self.visit_entries(from..to, key, v) {
                return false;
            }
            at = to;
        }
        true
    }

    /// Tests the entries in the given range for `key`. Returns `false` on cancellation.
    fn visit_entries<C: FnMut() -> bool>(
        &self,
        entries: Range<usize>,
        key: u64,
        v: &mut Visit<'_, C>,
    ) -> bool {
        let base = key_digits(key, v.bins as u32).map(|d| d as f64);
        for j in entries {
            if v.stop() {
                return false;
            }
            let b = self.entry_bytes(j);
            let far = (0..5).any(|k| {
                let low = (base[k] + f64::from(b[16 + k]) / 256.0) / v.bins;
                (low - v.shape.ratios[k]).abs() > v.reach
            });
            if far {
                continue;
            }
            let e = Entry::decode(b, key);
            let largest = f64::from(e.largest);
            if v.largest_range
                .is_some_and(|(lo, hi)| largest < lo * (1.0 - 1e-6) || largest > hi * (1.0 + 1e-6))
            {
                continue;
            }
            // A store opened from a file is checked here, entry by entry: an entry naming a star
            // outside the table is skipped.
            let vec = |s: u32| v.stars.vec(s as usize);
            let (Some(a), Some(b), Some(c), Some(d)) = (
                vec(e.stars[0]),
                vec(e.stars[1]),
                vec(e.stars[2]),
                vec(e.stars[3]),
            ) else {
                continue;
            };
            if v.region
                .is_some_and(|r| ![a, b, c, d].iter().all(|p| r.contains(p)))
            {
                continue;
            }
            let cat = edge_shape(&[a, b, c, d], angle);
            let err = (0..5)
                .map(|k| (cat.ratios[k] - v.shape.ratios[k]).abs())
                .fold(0.0, f64::max);
            if err <= v.tol {
                v.out.push(PatternMatch {
                    stars: e.stars,
                    ratio_error: err,
                    largest: cat.largest,
                });
            }
        }
        true
    }
}

struct Visit<'a, C> {
    stars: StarTable<'a>,
    shape: &'a Shape,
    tol: f64,
    bins: f64,
    reach: f64,
    largest_range: Option<(f64, f64)>,
    region: Option<&'a Region>,
    out: Vec<PatternMatch>,
    work: usize,
    cancelled: C,
}

impl<C: FnMut() -> bool> Visit<'_, C> {
    fn stop(&mut self) -> bool {
        self.work = self.work.wrapping_add(1);
        self.work % 64 == 0 && (self.cancelled)()
    }
}

/// Builds the directory from entries in store order.
#[derive(Default)]
pub(crate) struct DirectoryBuilder {
    keys: Vec<u64>,
    starts: Vec<u64>,
    count: u64,
    last: Option<Order>,
}

impl DirectoryBuilder {
    /// Records `e`. Returns an error if it repeats or precedes the previous entry in store order.
    pub(crate) fn push(&mut self, e: &Entry) -> Result<(), String> {
        if self.last.is_some_and(|l| l >= e.order()) {
            return Err("patterns are not in store order, or a pattern is repeated".into());
        }
        if e.stars.iter().any(|&s| s as usize >= MAX_STARS) {
            return Err(format!(
                "a star number does not fit in 32 bits ({MAX_STARS} stars)"
            ));
        }
        if self.keys.last() != Some(&e.key) {
            self.keys.push(e.key);
            self.starts.push(self.count);
        }
        self.count += 1;
        self.last = Some(e.order());
        Ok(())
    }

    /// Encodes the directory as bytes.
    pub(crate) fn finish(mut self) -> Vec<u8> {
        self.starts.push(self.count);
        let mut b = Vec::with_capacity(DIRECTORY_HEAD + 8 * (self.keys.len() + self.starts.len()));
        b.extend((self.keys.len() as u64).to_le_bytes());
        b.extend(CELL_NSIDE.to_le_bytes());
        b.extend((ENTRY_BYTES as u32).to_le_bytes());
        for k in &self.keys {
            b.extend(k.to_le_bytes());
        }
        for s in &self.starts {
            b.extend(s.to_le_bytes());
        }
        b
    }
}
