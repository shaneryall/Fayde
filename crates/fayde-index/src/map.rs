//! A read-only memory map of an index file, so that solves read pattern slots from the
//! operating system's page cache instead of a private copy. Every process that opens the same
//! file shares those pages, and a solve reads only the pages its lookups touch.
//!
//! [`map_read_only`] holds the only `unsafe` code in this crate.

use std::{fs::File, io, sync::Arc};

use memmap2::Mmap;

use crate::pattern::SLOT_BYTES;

/// Maps `file`, which must be open for reading.
///
/// The map is `unsafe` because the bytes can change if another program writes to or truncates
/// the file while it is mapped, and Rust's rules assume they can't. Fayde never does that:
/// [`crate::Index::write`] writes a new file and renames it over the old one, so an open map
/// keeps the old file's bytes. If another program truncates a mapped index, reading the lost
/// pages stops the process with a bus error. If it rewrites one in place, lookups read the new
/// bytes: Fayde only decodes numbers from them, and [`crate::Index::lookup`] skips any slot whose
/// stars aren't in the star table, so the effect is wrong pattern candidates, which the verifier
/// rejects against the catalog.
#[allow(unsafe_code)]
fn map_read_only(file: &File) -> io::Result<Mmap> {
    // SAFETY: see above. The map is read-only, and no code here hands out a reference that
    // outlives it: `SlotBytes` keeps the map alive behind an `Arc`.
    unsafe { Mmap::map(file) }
}

/// The whole mapped file, shared by every clone of an opened index.
pub(crate) struct MappedFile {
    map: Mmap,
}

impl MappedFile {
    pub(crate) fn new(file: &File, expected_len: u64) -> io::Result<Arc<Self>> {
        let map = map_read_only(file)?;
        if map.len() as u64 != expected_len {
            return Err(io::Error::other("the file changed while it was opened"));
        }
        Ok(Arc::new(Self { map }))
    }

    pub(crate) fn bytes(&self) -> &[u8] {
        &self.map
    }
}

/// The slot table inside a mapped file: `count` slots of [`SLOT_BYTES`] from byte `start`.
#[derive(Clone)]
pub(crate) struct SlotBytes {
    file: Arc<MappedFile>,
    start: usize,
    count: usize,
}

impl SlotBytes {
    /// `None` when the slots don't end inside the file.
    pub(crate) fn new(file: Arc<MappedFile>, start: usize, count: usize) -> Option<Self> {
        let end = count.checked_mul(SLOT_BYTES)?.checked_add(start)?;
        (end <= file.bytes().len()).then_some(Self { file, start, count })
    }

    pub(crate) fn count(&self) -> usize {
        self.count
    }

    /// Panics when `i` is not below [`Self::count`].
    pub(crate) fn slot(&self, i: usize) -> &[u8; SLOT_BYTES] {
        assert!(i < self.count, "slot {i} of {}", self.count);
        let at = self.start + i * SLOT_BYTES;
        self.file.bytes()[at..at + SLOT_BYTES]
            .try_into()
            .expect("SLOT_BYTES bytes")
    }

    pub(crate) fn file(&self) -> &MappedFile {
        &self.file
    }
}
