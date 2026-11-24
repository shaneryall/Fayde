//! Four-star pattern shapes, their hash keys and the pattern table.
//!
//! A shape is the five smaller edges over the largest, sorted, with the stars ordered by distance
//! from their centroid, nearest first (Brown & Stubis 2017, "TETRA: Star identification with hash
//! tables", AIAA/USU Conference on Small Satellites; ESA tetra3). Each ratio falls in one of
//! `bins` equal bins, and the five bins are the digits of a base-`bins` key. The table has a prime
//! number of slots, starts a key at slot key × 2654435761 mod size and probes linearly (Knuth
//! 1998, *The Art of Computer Programming* vol. 3, 2nd ed., §6.4); each slot keeps a 16-bit key
//! check (cedar-solve). Sky edges are angles in radians from [`angle`] (Vincenty 1975, *Survey
//! Review* 23(176), 88); image edges are pixel distances from [`planar`].

use fayde_core::Portable;
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Shape {
    pub ratios: [f64; 5],
    pub largest: f64,
}

pub fn shape_of<const D: usize>(
    points: &[[f64; D]; 4],
    dist: impl Fn(&[f64; D], &[f64; D]) -> f64,
) -> (Shape, [usize; 4]) {
    let shape = edge_shape(points, dist);
    let mut centroid = [0.0; D];
    for p in points {
        for d in 0..D {
            centroid[d] += p[d] / 4.0;
        }
    }
    let mut order = [0usize, 1, 2, 3];
    let r = |i: usize| -> f64 { (0..D).map(|d| (points[i][d] - centroid[d]).ppowi(2)).sum() };
    order.sort_by(|&a, &b| r(a).total_cmp(&r(b)).then(a.cmp(&b)));
    (shape, order)
}

pub(crate) fn edge_shape<const D: usize>(
    points: &[[f64; D]; 4],
    dist: impl Fn(&[f64; D], &[f64; D]) -> f64,
) -> Shape {
    let mut edges = [0.0f64; 6];
    let mut k = 0;
    for i in 0..4 {
        for j in i + 1..4 {
            edges[k] = dist(&points[i], &points[j]);
            k += 1;
        }
    }
    edges.sort_by(f64::total_cmp);
    let largest = edges[5];
    let mut ratios = [0.0; 5];
    for i in 0..5 {
        ratios[i] = if largest > 0.0 {
            edges[i] / largest
        } else {
            0.0
        };
    }
    Shape { ratios, largest }
}

pub fn angle(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let c = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    (c[0] * c[0] + c[1] * c[1] + c[2] * c[2])
        .sqrt()
        .patan2(a[0] * b[0] + a[1] * b[1] + a[2] * b[2])
}

pub fn planar(a: &[f64; 2], b: &[f64; 2]) -> f64 {
    (a[0] - b[0]).phypot(a[1] - b[1])
}

// Largest b with b⁵ ≤ 2⁶⁴: the five base-b digits of a key fit in a u64.
pub const MAX_BINS: u32 = 7131;

pub fn bins_for(max_error: f64) -> u32 {
    ((0.25 / max_error).round() as u32).max(1)
}

fn bin(r: f64, bins: u32) -> u64 {
    ((r * f64::from(bins)).floor().max(0.0) as u64).min(u64::from(bins) - 1)
}

/// Encodes the position of `r` within its bin in 256 steps, rounding down. A ratio of 1 maps to
/// 255 in the last bin. Format 3 uses this value to skip candidates before reading their stars.
pub(crate) fn residual(r: f64, bins: u32) -> u8 {
    let within = r * f64::from(bins) - bin(r, bins) as f64;
    (within * 256.0).floor().clamp(0.0, 255.0) as u8
}

/// Unpacks the five bin numbers in ratio order, starting with the first ratio's bin.
pub(crate) fn key_digits(key: u64, bins: u32) -> [u64; 5] {
    let mut rest = key;
    [0; 5].map(|_| {
        let digit = rest % u64::from(bins);
        rest /= u64::from(bins);
        digit
    })
}

pub fn key(ratios: &[f64; 5], bins: u32) -> u64 {
    pack_key(ratios.map(|r| bin(r, bins)), bins)
}

fn pack_key(digits: [u64; 5], bins: u32) -> u64 {
    digits
        .into_iter()
        .rev()
        .fold(0, |key, digit| key * u64::from(bins) + digit)
}

pub(crate) struct KeyWindow {
    bounds: [(u64, u64); 5],
    bins: u32,
}

impl KeyWindow {
    pub(crate) fn new(ratios: &[f64; 5], tol: f64, bins: u32) -> Self {
        Self {
            bounds: ratios.map(|r| (bin(r - tol, bins), bin(r + tol, bins))),
            bins,
        }
    }

    /// The number of keys that [`Self::keys`] lists.
    pub(crate) fn len(&self) -> u64 {
        if self.bounds.iter().any(|&(lo, hi)| lo > hi) {
            return 0;
        }
        // `upto[j]` counts the non-decreasing digit prefixes, within the bounds so far, whose last
        // digit is at most `start + j`.
        let (lo, hi) = self.bounds[0];
        let mut start = lo;
        let mut upto: Vec<u64> = (1..=hi - lo + 1).collect();
        for &(lo, hi) in &self.bounds[1..] {
            let mut total = 0u64;
            let next = (lo..=hi)
                .map(|v| {
                    let ending_below = match v.checked_sub(start) {
                        Some(j) => upto[(j as usize).min(upto.len() - 1)],
                        None => 0,
                    };
                    total = total.saturating_add(ending_below);
                    total
                })
                .collect();
            start = lo;
            upto = next;
        }
        upto.last().copied().unwrap_or(0)
    }

    pub(crate) fn contains(&self, ratios: &[f64; 5]) -> bool {
        self.bounds
            .iter()
            .zip(ratios)
            .all(|(&(lo, hi), &ratio)| (lo..=hi).contains(&bin(ratio, self.bins)))
    }

    /// Returns whether every digit of `key` falls within the window.
    pub(crate) fn contains_key(&self, key: u64) -> bool {
        key_digits(key, self.bins)
            .iter()
            .zip(&self.bounds)
            .all(|(digit, &(lo, hi))| (lo..=hi).contains(digit))
    }

    pub(crate) fn keys(&self) -> impl Iterator<Item = u64> + '_ {
        self.digits().map(|digits| pack_key(digits, self.bins))
    }

    /// The digits of each key in the window whose digits never decrease, in increasing key order.
    ///
    /// A shape's ratios are sorted and [`bin`] never decreases, so no stored key has a digit
    /// smaller than the one before it. Listing only those keys leaves lookups unchanged and skips
    /// probing for keys that no pattern has.
    fn digits(&self) -> impl Iterator<Item = [u64; 5]> + '_ {
        let mut lows = self.bounds.map(|(lo, _)| lo);
        for i in 1..5 {
            lows[i] = lows[i].max(lows[i - 1]);
        }
        let mut next = lows
            .iter()
            .zip(&self.bounds)
            .all(|(&low, &(_, hi))| low <= hi)
            .then_some(lows);
        std::iter::from_fn(move || {
            let digits = next.take()?;
            let mut following = digits;
            for i in 0..5 {
                let limit = match following.get(i + 1) {
                    Some(&above) => self.bounds[i].1.min(above),
                    None => self.bounds[i].1,
                };
                if following[i] < limit {
                    following[i] += 1;
                    following[..i].copy_from_slice(&lows[..i]);
                    next = Some(following);
                    break;
                }
            }
            Some(digits)
        })
    }
}

pub fn keys_within(ratios: &[f64; 5], tol: f64, bins: u32) -> Vec<u64> {
    let window = KeyWindow::new(ratios, tol, bins);
    let centre = ratios.map(|r| bin(r, bins));
    let mut ranked: Vec<_> = window
        .digits()
        .map(|digits| {
            let distance: u64 = digits
                .into_iter()
                .zip(centre)
                .map(|(digit, at)| digit.abs_diff(at))
                .sum();
            (distance, pack_key(digits, bins))
        })
        .collect();
    ranked.sort_unstable();
    ranked.into_iter().map(|(_, key)| key).collect()
}

// 2654435761, the prime nearest 2³²/φ (Knuth 1998, *The Art of Computer Programming*
// vol. 3, 2nd ed., §6.4).
const MAGIC_MULT: u128 = 2_654_435_761;

fn home(key: u64, size: usize) -> usize {
    ((u128::from(key) * MAGIC_MULT) % size as u128) as usize
}

pub fn key_check(key: u64) -> u16 {
    // ⌊2⁶⁴/φ⌋, the 64-bit counterpart of MAGIC_MULT; the product's top 16 bits are the check.
    (key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 48) as u16
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Slot {
    pub stars: [u32; 4],
    pub check: u16,
    pub largest: f32,
}

impl Slot {
    pub const EMPTY: Slot = Slot {
        stars: [u32::MAX; 4],
        check: 0,
        largest: 0.0,
    };

    pub fn is_empty(&self) -> bool {
        self.stars[0] == u32::MAX
    }
}

/// Bytes of one slot in an index file: four star numbers (u32), the key check (u16) and the
/// largest edge (f32), little-endian.
pub(crate) const SLOT_BYTES: usize = 22;

pub(crate) fn decode_slot(b: &[u8; SLOT_BYTES]) -> Slot {
    let word = |i: usize| u32::from_le_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]]);
    Slot {
        stars: [word(0), word(4), word(8), word(12)],
        check: u16::from_le_bytes([b[16], b[17]]),
        largest: f32::from_le_bytes([b[18], b[19], b[20], b[21]]),
    }
}

#[derive(Clone)]
enum Slots {
    Owned(Vec<Slot>),
    Mapped(crate::map::SlotBytes),
}

/// The hash table of patterns. A table built in memory or read with [`crate::Index::read`] holds
/// its slots; a table opened with [`crate::Index::open`] reads them from the mapped index file.
#[derive(Clone)]
pub struct PatternTable {
    slots: Slots,
    len: usize,
}

impl std::fmt::Debug for PatternTable {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("PatternTable")
            .field("slot_count", &self.slot_count())
            .field("len", &self.len)
            .field("mapped", &matches!(self.slots, Slots::Mapped(_)))
            .finish()
    }
}

impl PartialEq for PatternTable {
    fn eq(&self, other: &Self) -> bool {
        self.len == other.len
            && self.slot_count() == other.slot_count()
            && self.slots().eq(other.slots())
    }
}

impl PatternTable {
    pub fn for_patterns(n: usize) -> Self {
        Self {
            slots: Slots::Owned(vec![Slot::EMPTY; Self::slots_for(n)]),
            len: 0,
        }
    }

    /// Returns a prime slot count that keeps a table of `n` patterns at most one third full. For
    /// positive `n`, this is the first prime greater than `3 * n`.
    pub fn slots_for(n: usize) -> usize {
        next_prime(3 * n.max(1) + 1)
    }

    pub fn from_slots(slots: Vec<Slot>) -> Self {
        let len = slots.iter().filter(|s| !s.is_empty()).count();
        Self {
            slots: Slots::Owned(slots),
            len,
        }
    }

    /// `len` is the number of filled slots that the index metadata states; it is not counted.
    pub(crate) fn mapped(bytes: crate::map::SlotBytes, len: usize) -> Self {
        Self {
            slots: Slots::Mapped(bytes),
            len,
        }
    }

    pub(crate) fn mapped_bytes(&self) -> Option<&crate::map::SlotBytes> {
        match &self.slots {
            Slots::Mapped(m) => Some(m),
            Slots::Owned(_) => None,
        }
    }

    /// The number of slots, filled and empty.
    pub fn slot_count(&self) -> usize {
        match &self.slots {
            Slots::Owned(v) => v.len(),
            Slots::Mapped(m) => m.count(),
        }
    }

    /// Slot `i`. Panics when `i` is not below [`Self::slot_count`].
    pub fn slot(&self, i: usize) -> Slot {
        match &self.slots {
            Slots::Owned(v) => v[i],
            Slots::Mapped(m) => decode_slot(m.slot(i)),
        }
    }

    /// Every slot in table order, filled and empty.
    pub fn slots(&self) -> impl Iterator<Item = Slot> + '_ {
        (0..self.slot_count()).map(move |i| self.slot(i))
    }

    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Panics on a table opened from a file, which is read-only.
    pub fn insert(&mut self, key: u64, stars: [u32; 4], largest: f64) {
        let Slots::Owned(slots) = &mut self.slots else {
            panic!("a pattern table opened from a file is read-only");
        };
        assert!(self.len < slots.len(), "pattern table full");
        let size = slots.len();
        let mut i = home(key, size);
        while !slots[i].is_empty() {
            i = (i + 1) % size;
        }
        slots[i] = Slot {
            stars,
            check: key_check(key),
            largest: largest as f32,
        };
        self.len += 1;
    }

    pub fn probe(&self, key: u64) -> impl Iterator<Item = Slot> + '_ {
        let check = key_check(key);
        self.probe_chain(key).filter(move |s| s.check == check)
    }

    pub(crate) fn probe_chain(&self, key: u64) -> impl Iterator<Item = Slot> + '_ {
        let size = self.slot_count();
        let start = if size == 0 { 0 } else { home(key, size) };
        (0..size)
            .map(move |k| self.slot((start + k) % size))
            .take_while(|s| !s.is_empty())
    }
}

fn next_prime(mut n: usize) -> usize {
    let is_prime = |n: usize| {
        if n < 2 {
            return false;
        }
        let mut d = 2;
        while d * d <= n {
            if n % d == 0 {
                return false;
            }
            d += 1;
        }
        true
    };
    while !is_prime(n) {
        n += 1;
    }
    n
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_empty_table_probes_without_panicking() {
        let t = PatternTable::from_slots(Vec::new());
        assert_eq!(t.probe(12345).count(), 0);
    }

    fn rot(v: [f64; 3], axis: [f64; 3], a: f64) -> [f64; 3] {
        let (s, c) = a.psin_cos();
        let d = axis[0] * v[0] + axis[1] * v[1] + axis[2] * v[2];
        let x = [
            axis[1] * v[2] - axis[2] * v[1],
            axis[2] * v[0] - axis[0] * v[2],
            axis[0] * v[1] - axis[1] * v[0],
        ];
        [0, 1, 2].map(|i| v[i] * c + x[i] * s + axis[i] * d * (1.0 - c))
    }

    fn unit(ra: f64, dec: f64) -> [f64; 3] {
        let (ra, dec) = (ra.to_radians(), dec.to_radians());
        [dec.pcos() * ra.pcos(), dec.pcos() * ra.psin(), dec.psin()]
    }

    /// Uniform numbers in [0, 1) from a fixed xorshift sequence.
    fn uniform(seed: u64) -> impl FnMut() -> f64 {
        let mut s = seed;
        move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    #[test]
    fn a_window_lists_the_non_decreasing_keys_of_its_bounds_in_order() {
        let mut next = uniform(0x2545_F491_4F6C_DD1D);
        for case in 0..1_200 {
            let bins = [3, 7, 50, 120][case % 4];
            let mut ratios = [0.0; 5].map(|_| next());
            if case % 3 != 0 {
                ratios.sort_by(f64::total_cmp);
            }
            let window = KeyWindow::new(&ratios, 0.002 + 0.03 * next(), bins);
            let b = window.bounds;
            let mut expected = Vec::new();
            for d4 in b[4].0..=b[4].1 {
                for d3 in b[3].0..=b[3].1 {
                    for d2 in b[2].0..=b[2].1 {
                        for d1 in b[1].0..=b[1].1 {
                            for d0 in b[0].0..=b[0].1 {
                                let digits = [d0, d1, d2, d3, d4];
                                if digits.windows(2).all(|p| p[0] <= p[1]) {
                                    expected.push(pack_key(digits, bins));
                                }
                            }
                        }
                    }
                }
            }
            assert_eq!(window.keys().collect::<Vec<_>>(), expected, "case {case}");
            assert_eq!(window.len(), expected.len() as u64, "case {case}");
        }
    }

    #[test]
    fn stored_keys_never_decrease_and_lie_in_their_own_window() {
        let mut next = uniform(0x9E37_79B9_7F4A_7C15);
        for _ in 0..500 {
            let (ra, dec) = (360.0 * next(), 170.0 * next() - 85.0);
            let points = [0; 4].map(|_| unit(ra + 2.0 * next(), dec + 2.0 * next()));
            let (shape, _) = shape_of(&points, angle);
            for bins in [7, 50, 1_000, MAX_BINS] {
                let k = key(&shape.ratios, bins);
                assert!(key_digits(k, bins).windows(2).all(|p| p[0] <= p[1]));
                if bins <= 1_000 {
                    assert!(KeyWindow::new(&shape.ratios, 0.002, bins)
                        .keys()
                        .any(|w| w == k));
                }
            }
        }
    }

    #[test]
    fn shape_is_rotation_invariant_and_order_follows_stars() {
        let p = [
            unit(10.0, 5.0),
            unit(10.3, 5.1),
            unit(10.1, 5.4),
            unit(10.25, 4.85),
        ];
        let (s1, o1) = shape_of(&p, angle);
        let axis = {
            let a = [0.3f64, -0.5, 0.8];
            let n = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
            a.map(|x| x / n)
        };
        let q = p.map(|v| rot(v, axis, 1.234));
        let (s2, o2) = shape_of(&q, angle);
        for i in 0..5 {
            assert!((s1.ratios[i] - s2.ratios[i]).abs() < 1e-12);
        }
        assert!((s1.largest - s2.largest).abs() < 1e-14);
        assert_eq!(o1, o2);
        let shuffled = [p[2], p[0], p[3], p[1]];
        let (_, o3) = shape_of(&shuffled, angle);
        let names = [2, 0, 3, 1];
        assert_eq!(o3.map(|i| names[i]), o1);
    }

    #[test]
    fn keys_within_contains_true_key_nearest_first() {
        let bins = bins_for(0.005);
        assert_eq!(bins, 50);
        let r = [0.21, 0.33, 0.501, 0.62, 0.9];
        let k = key(&r, bins);
        let ks = keys_within(&r, 0.004, bins);
        assert_eq!(ks[0], k);
        assert!(ks.len() >= 2 && ks.len() <= 32);
        let mut sorted = ks.clone();
        sorted.dedup();
        assert_eq!(sorted.len(), ks.len());
    }

    #[test]
    fn table_insert_probe() {
        let mut t = PatternTable::for_patterns(1000);
        for k in 0..1000u64 {
            t.insert(k * 7919, [k as u32, 1, 2, 3], 0.01);
        }
        assert_eq!(t.len(), 1000);
        for k in 0..1000u64 {
            let hits: Vec<_> = t.probe(k * 7919).collect();
            assert!(hits.iter().any(|s| s.stars[0] == k as u32), "key {k}");
        }
        assert_eq!(next_prime(3001), 3001);
        assert_eq!(next_prime(3002), 3011);
    }
}
