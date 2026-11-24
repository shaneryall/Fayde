//! Index stars and the k-d tree for radius searches on their unit vectors
//! (Bentley 1975, *Commun. ACM* 18(9), 509).
//!
//! Formats 1 and 2 keep the decoded stars in memory and build the tree on first use. In format 3,
//! each star record occupies [`STAR_BYTES`] bytes. Fayde stores the star numbers in k-d tree order
//! in the `TREE` section, one little-endian `u32` per star. Patterns use the original star numbers.
//! Storing the tree lets Fayde use the star records and tree directly from the mapped file, or
//! from the file bytes in memory, so opening copies no star and builds no tree. Storing the tree
//! instead of building it on first use is a Fayde choice.

use std::{fmt, ops::Range, sync::OnceLock};

use crate::{
    kdtree::{self, Nodes},
    sorted::Source,
    IndexStar,
};

/// Size in bytes of a star record in formats 2 and 3. Each record holds a unit vector (3 × `f64`),
/// a magnitude (`f32`), a catalog number (`u64`), and a pattern flag (`u8`).
pub(crate) const STAR_BYTES: usize = 37;

pub(crate) fn encode_star(s: &IndexStar) -> [u8; STAR_BYTES] {
    let mut b = [0u8; STAR_BYTES];
    for (i, c) in s.vec.iter().enumerate() {
        b[8 * i..8 * i + 8].copy_from_slice(&c.to_le_bytes());
    }
    b[24..28].copy_from_slice(&s.mag.to_le_bytes());
    b[28..36].copy_from_slice(&s.id.to_le_bytes());
    b[36] = u8::from(s.pattern);
    b
}

pub(crate) fn decode_star(b: &[u8; STAR_BYTES]) -> IndexStar {
    IndexStar {
        vec: decode_vec(b),
        mag: f32::from_le_bytes(b[24..28].try_into().expect("4 bytes")),
        id: u64::from_le_bytes(b[28..36].try_into().expect("8 bytes")),
        pattern: b[36] & 1 == 1,
    }
}

fn decode_vec(b: &[u8]) -> [f64; 3] {
    let f = |i: usize| f64::from_le_bytes(b[i..i + 8].try_into().expect("8 bytes"));
    [f(0), f(8), f(16)]
}

/// Storage for the star table and its k-d tree.
#[derive(Clone)]
pub(crate) enum StarStore {
    /// Decoded stars and a cached tree order, computed on first use.
    Owned {
        stars: Vec<IndexStar>,
        order: OnceLock<Vec<u32>>,
    },
    /// Byte ranges in `source` for the star records and the star numbers in tree order.
    InPlace {
        source: Source,
        records: Range<usize>,
        order: Range<usize>,
    },
}

impl fmt::Debug for StarStore {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (kind, n) = match self {
            Self::Owned { stars, .. } => ("in memory", stars.len()),
            Self::InPlace { records, .. } => ("in place", records.len() / STAR_BYTES),
        };
        write!(f, "StarStore({n} stars {kind})")
    }
}

impl StarStore {
    pub(crate) fn owned(stars: Vec<IndexStar>) -> Self {
        Self::Owned {
            stars,
            order: OnceLock::new(),
        }
    }

    /// Checks that `records` spans whole star records and that `order` has room for exactly one
    /// tree entry per star. Both ranges refer to `source`. Use [`Self::check`] to check the order.
    pub(crate) fn in_place(
        source: Source,
        records: Range<usize>,
        order: Range<usize>,
    ) -> Result<Self, String> {
        if records.len() % STAR_BYTES != 0 || order.len() != 4 * (records.len() / STAR_BYTES) {
            return Err("star table and tree have different lengths".into());
        }
        Ok(Self::InPlace {
            source,
            records,
            order,
        })
    }

    pub(crate) fn table(&self) -> StarTable<'_> {
        StarTable(match self {
            Self::Owned { stars, .. } => Table::Slice(stars),
            Self::InPlace {
                source, records, ..
            } => Table::Records(&source.bytes()[records.clone()]),
        })
    }

    pub(crate) fn tree(&self) -> StarTree<'_> {
        let stars = self.table();
        let order = match self {
            Self::Owned { stars: s, order } => Order::Slice(order.get_or_init(|| {
                let points: Vec<[f64; 3]> = s.iter().map(|s| s.vec).collect();
                kdtree::tree_order(&points)
            })),
            Self::InPlace { source, order, .. } => Order::Bytes(&source.bytes()[order.clone()]),
        };
        StarTree { stars, order }
    }

    /// Checks each stored star number against the order [`kdtree::tree_order`] computes from the
    /// star vectors.
    pub(crate) fn check(&self) -> Result<(), String> {
        let Self::InPlace { .. } = self else {
            return Ok(());
        };
        let tree = self.tree();
        let points: Vec<[f64; 3]> = tree.stars.iter().map(|s| s.vec).collect();
        let expected = kdtree::tree_order(&points);
        if (0..tree.len()).any(|k| tree.order.at(k) != expected[k]) {
            return Err("star tree does not match the star table".into());
        }
        Ok(())
    }
}

/// A star table indexed by the star numbers used in patterns.
#[derive(Clone, Copy)]
pub struct StarTable<'a>(Table<'a>);

#[derive(Clone, Copy)]
enum Table<'a> {
    Slice(&'a [IndexStar]),
    Records(&'a [u8]),
}

impl<'a> StarTable<'a> {
    pub fn len(&self) -> usize {
        match self.0 {
            Table::Slice(s) => s.len(),
            Table::Records(b) => b.len() / STAR_BYTES,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Returns star `i`, or `None` if it falls outside the table.
    pub fn get(&self, i: usize) -> Option<IndexStar> {
        match self.0 {
            Table::Slice(s) => s.get(i).copied(),
            Table::Records(b) => Some(decode_star(
                b.get(record(i, STAR_BYTES)?)?
                    .try_into()
                    .expect("STAR_BYTES bytes"),
            )),
        }
    }

    /// Returns the unit vector of star `i`, or `None` if it falls outside the table.
    pub fn vec(&self, i: usize) -> Option<[f64; 3]> {
        match self.0 {
            Table::Slice(s) => s.get(i).map(|s| s.vec),
            Table::Records(b) => Some(decode_vec(b.get(record(i, 24)?)?)),
        }
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = IndexStar> + 'a {
        let table = *self;
        (0..table.len()).map(move |i| table.get(i).expect("star within the table"))
    }
}

/// The first `len` bytes of star record `i`, or `None` when the offset overflows.
fn record(i: usize, len: usize) -> Option<Range<usize>> {
    let start = i.checked_mul(STAR_BYTES)?;
    Some(start..start.checked_add(len)?)
}

impl<'a> From<&'a [IndexStar]> for StarTable<'a> {
    fn from(stars: &'a [IndexStar]) -> Self {
        Self(Table::Slice(stars))
    }
}

impl PartialEq for StarTable<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.len() == other.len() && self.iter().eq(other.iter())
    }
}

impl fmt::Debug for StarTable<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "StarTable({} stars)", self.len())
    }
}

#[derive(Clone, Copy)]
enum Order<'a> {
    Slice(&'a [u32]),
    Bytes(&'a [u8]),
}

impl Order<'_> {
    fn at(&self, k: usize) -> u32 {
        match self {
            Self::Slice(s) => s[k],
            Self::Bytes(b) => u32::from_le_bytes(b[4 * k..4 * k + 4].try_into().expect("4 bytes")),
        }
    }
}

/// A k-d tree for radius searches on star unit vectors. Use [`kdtree::chord`] to convert an
/// angular radius in radians to a chord length.
#[derive(Clone, Copy)]
pub struct StarTree<'a> {
    stars: StarTable<'a>,
    order: Order<'a>,
}

impl Nodes<3> for StarTree<'_> {
    fn count(&self) -> usize {
        self.stars.len()
    }

    /// Returns the star number and unit vector at tree position `k`. If a damaged tree refers
    /// outside the table, NaN coordinates make the search skip that node and its descendants.
    fn node(&self, k: usize) -> (usize, [f64; 3]) {
        let i = self.order.at(k) as usize;
        (i, self.stars.vec(i).unwrap_or([f64::NAN; 3]))
    }
}

impl StarTree<'_> {
    pub fn len(&self) -> usize {
        self.stars.len()
    }

    pub fn is_empty(&self) -> bool {
        self.stars.is_empty()
    }

    /// Returns the star numbers within chord distance `r` of `q`, in increasing order.
    pub fn within(&self, q: [f64; 3], r: f64) -> Vec<usize> {
        kdtree::within(self, q, r)
    }

    /// Returns whether any star lies within chord distance `r` of `q`.
    pub fn any_within(&self, q: [f64; 3], r: f64) -> bool {
        kdtree::any_within(self, q, r)
    }
}
