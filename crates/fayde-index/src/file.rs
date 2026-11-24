//! The index file: writing, reading and checking it.
//!
//! Each file starts with `FAYDEIDX`, the format version, and JSON metadata. It ends with the
//! 64-bit FNV-1a hash of all preceding bytes (Fowler, Noll, and Vo, RFC 9923, Noll et al. 2026).
//! Binary numbers are little-endian. The writer creates a temporary file beside the target and
//! renames it into place.
//!
//! Formats 1 and 2 store the star table followed by the pattern-table slots. Format 1 omits the
//! pattern flag, so the reader treats every star as a pattern star. Format 3 aligns each section
//! to an 8-byte boundary. The `STAR` section holds the star records. The writer derives the k-d
//! tree from their unit vectors and writes the star numbers in tree order to `TREE`. The `PENT`
//! section holds the sorted patterns, and `PKEY` holds their key directory. See [`crate::stars`]
//! for the star and tree layouts and [`crate::sorted`] for the pattern and directory layouts.
//! The writer can stream entries before it knows the directory size. The section table follows the
//! data. The table stores a section count and a tag, offset, and length for each section. The
//! table's own offset follows it.
//!
//! [`Index::read`] loads and verifies the index. [`Index::open`] maps the file and checks its
//! layout. For formats 1 and 2, it also loads the star table. For format 3, it leaves the star
//! records, tree nodes, and pattern entries in the map. Call [`Index::verify`] to check the
//! content hash, every pattern, and the stored tree in format 3.

use std::{
    fmt,
    io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
};

use crate::{
    map::{MappedFile, SlotBytes},
    pattern::{decode_slot, PatternTable, SLOT_BYTES},
    sorted::{DirectoryBuilder, Entry, SortedPatterns, Source, MAX_STARS},
    stars::{encode_star, StarStore, StarTable, STAR_BYTES},
    Index, IndexMeta, IndexStar, Patterns, FORMAT_VERSION, SORTED_FORMAT_VERSION,
};

const MAGIC: &[u8; 8] = b"FAYDEIDX";
const STAR_TAG: &[u8; 4] = b"STAR";
const TREE_TAG: &[u8; 4] = b"TREE";
const ENTRIES_TAG: &[u8; 4] = b"PENT";
const DIRECTORY_TAG: &[u8; 4] = b"PKEY";
const CHUNK: usize = 1 << 16;
const FILE_BUFFER: usize = 1 << 20;

#[derive(Debug)]
pub enum IndexFileError {
    Io(PathBuf, std::io::Error),
    Invalid(PathBuf, String),
}

impl fmt::Display for IndexFileError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(p, e) => write!(f, "{}: {e}", p.display()),
            Self::Invalid(p, s) => write!(f, "{}: {s}", p.display()),
        }
    }
}

impl std::error::Error for IndexFileError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(_, e) => Some(e),
            _ => None,
        }
    }
}

/// Computes the FNV-1a hash of `bytes`.
pub(crate) fn fnv(bytes: &[u8]) -> u64 {
    let mut h = Fnv::new();
    h.update(bytes);
    h.0
}

struct Fnv(u64);

impl Fnv {
    fn new() -> Self {
        // FNV-1a 64-bit offset basis (Noll et al. 2026, RFC 9923).
        Self(0xcbf2_9ce4_8422_2325)
    }
    fn update(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 ^= u64::from(b);
            // FNV 64-bit prime, 2⁴⁰ + 2⁸ + 0xb3 (Noll et al. 2026, RFC 9923).
            self.0 = self.0.wrapping_mul(0x0100_0000_01b3);
        }
    }
}

fn emit<E>(
    index: &Index,
    table: &PatternTable,
    mut sink: impl FnMut(&[u8]) -> Result<(), E>,
) -> Result<(), E> {
    let meta = serde_json::to_vec(&index.meta).expect("metadata serializes");
    let mut b: Vec<u8> = Vec::with_capacity(CHUNK + 64);
    b.extend_from_slice(MAGIC);
    b.extend(FORMAT_VERSION.to_le_bytes());
    b.extend((meta.len() as u32).to_le_bytes());
    b.extend(&meta);
    let stars = index.stars();
    b.extend((stars.len() as u64).to_le_bytes());
    for s in stars.iter() {
        b.extend(encode_star(&s));
        if b.len() >= CHUNK {
            sink(&b)?;
            b.clear();
        }
    }
    b.extend((table.slot_count() as u64).to_le_bytes());
    for s in table.slots() {
        for id in s.stars {
            b.extend(id.to_le_bytes());
        }
        b.extend(s.check.to_le_bytes());
        b.extend(s.largest.to_le_bytes());
        if b.len() >= CHUNK {
            sink(&b)?;
            b.clear();
        }
    }
    sink(&b)
}

/// Returns the content hash, computing it from format 2 bytes for an in-memory pattern table.
pub(crate) fn content_hash(index: &Index) -> u64 {
    let Patterns::Table(table) = &index.patterns else {
        return index.content_hash;
    };
    let mut h = Fnv::new();
    let hashed: Result<(), std::convert::Infallible> = emit(index, table, |bytes| {
        h.update(bytes);
        Ok(())
    });
    match hashed {
        Ok(()) => h.0,
        Err(never) => match never {},
    }
}

/// Buffers small writes and tracks the current byte offset.
struct Out<S> {
    sink: S,
    pos: u64,
    buf: Vec<u8>,
}

impl<E, S: FnMut(&[u8]) -> Result<(), E>> Out<S> {
    fn put(&mut self, bytes: &[u8]) -> Result<(), E> {
        self.buf.extend_from_slice(bytes);
        self.pos += bytes.len() as u64;
        if self.buf.len() >= CHUNK {
            (self.sink)(&self.buf)?;
            self.buf.clear();
        }
        Ok(())
    }

    /// Pads the output with zeros to the next 8-byte boundary.
    fn align(&mut self) -> Result<(), E> {
        let pad = (8 - self.pos % 8) % 8;
        self.put(&[0u8; 8][..pad as usize])
    }

    fn flush(&mut self) -> Result<(), E> {
        (self.sink)(&self.buf)?;
        self.buf.clear();
        Ok(())
    }
}

/// Writes the format 3 contents up to the final hash. Supply `meta.pattern_count` entries in
/// store order.
pub(crate) fn emit3<E>(
    meta: &IndexMeta,
    stars: StarTable<'_>,
    entries: impl Iterator<Item = Result<Entry, E>>,
    sink: impl FnMut(&[u8]) -> Result<(), E>,
    invalid: impl Fn(String) -> E,
) -> Result<(), E> {
    if stars.len() > MAX_STARS {
        return Err(invalid(format!(
            "{} stars; format {SORTED_FORMAT_VERSION} holds at most {MAX_STARS}",
            stars.len()
        )));
    }
    let meta_json = serde_json::to_vec(meta).expect("metadata serializes");
    let mut out = Out {
        sink,
        pos: 0,
        buf: Vec::with_capacity(CHUNK + 64),
    };
    out.put(MAGIC)?;
    out.put(&SORTED_FORMAT_VERSION.to_le_bytes())?;
    out.put(&(meta_json.len() as u32).to_le_bytes())?;
    out.put(&meta_json)?;
    let mut sections: Vec<(&[u8; 4], u64, u64)> = Vec::new();

    out.align()?;
    let at = out.pos;
    out.put(&(stars.len() as u64).to_le_bytes())?;
    for s in stars.iter() {
        out.put(&encode_star(&s))?;
    }
    sections.push((STAR_TAG, at, out.pos - at));

    // The tree is made here from the stars, never copied from an index, so a file that was
    // written always holds the tree of its own stars.
    out.align()?;
    let at = out.pos;
    let points: Vec<[f64; 3]> = stars.iter().map(|s| s.vec).collect();
    for i in crate::kdtree::tree_order(&points) {
        out.put(&i.to_le_bytes())?;
    }
    sections.push((TREE_TAG, at, out.pos - at));

    out.align()?;
    let at = out.pos;
    let mut directory = DirectoryBuilder::default();
    for e in entries {
        let e = e?;
        if e.stars.iter().any(|&s| s as usize >= stars.len()) {
            return Err(invalid(
                "pattern refers to a star outside the star table".into(),
            ));
        }
        directory.push(&e).map_err(&invalid)?;
        out.put(&e.encode())?;
    }
    sections.push((ENTRIES_TAG, at, out.pos - at));
    let count = (out.pos - at) / crate::sorted::ENTRY_BYTES as u64;
    if count != meta.pattern_count as u64 {
        return Err(invalid(format!(
            "{count} patterns written, the metadata says {}",
            meta.pattern_count
        )));
    }

    out.align()?;
    let at = out.pos;
    out.put(&directory.finish())?;
    sections.push((DIRECTORY_TAG, at, out.pos - at));

    out.align()?;
    let table_at = out.pos;
    out.put(&(sections.len() as u32).to_le_bytes())?;
    out.put(&0u32.to_le_bytes())?;
    for (tag, at, len) in sections {
        out.put(tag)?;
        out.put(&0u32.to_le_bytes())?;
        out.put(&at.to_le_bytes())?;
        out.put(&len.to_le_bytes())?;
    }
    out.put(&table_at.to_le_bytes())?;
    out.flush()
}

/// Format 3 metadata and byte ranges for the star records, tree nodes, pattern entries, and key
/// directory.
struct Layout3 {
    meta: IndexMeta,
    records: std::ops::Range<usize>,
    tree: std::ops::Range<usize>,
    entries: std::ops::Range<usize>,
    directory: std::ops::Range<usize>,
}

/// Reads the format 3 layout and checks the star and tree lengths. Supply the complete file,
/// including its hash. The caller handles hash verification.
fn parse3(b: &[u8]) -> Result<Layout3, String> {
    let truncated = || "truncated".to_string();
    if b.len() < 16 + 16 {
        return Err(truncated());
    }
    let u32_at = |at: usize| u32::from_le_bytes(b[at..at + 4].try_into().expect("4 bytes"));
    let u64_at = |at: usize| u64::from_le_bytes(b[at..at + 8].try_into().expect("8 bytes"));
    let meta_len = u32_at(12) as usize;
    let meta_end = 16usize.checked_add(meta_len).ok_or_else(truncated)?;
    let content = b.len() - 8;
    let table_at = usize::try_from(u64_at(content - 8)).map_err(|_| truncated())?;
    if meta_end > table_at || table_at.checked_add(8).is_none_or(|e| e > content - 8) {
        return Err("section table outside the file".into());
    }
    let meta: IndexMeta =
        serde_json::from_slice(&b[16..meta_end]).map_err(|e| format!("metadata: {e}"))?;
    let count = u32_at(table_at) as usize;
    if Some(content - 8)
        != count
            .checked_mul(24)
            .and_then(|n| n.checked_add(table_at + 8))
    {
        return Err("section table has the wrong length".into());
    }
    let find = |tag: &[u8; 4]| -> Result<std::ops::Range<usize>, String> {
        let mut found = None;
        for i in 0..count {
            let at = table_at + 8 + 24 * i;
            if &b[at..at + 4] != tag {
                continue;
            }
            let start = usize::try_from(u64_at(at + 8)).map_err(|_| truncated())?;
            let len = usize::try_from(u64_at(at + 16)).map_err(|_| truncated())?;
            let end = start.checked_add(len).ok_or_else(truncated)?;
            if start < meta_end || end > table_at {
                return Err("a section lies outside the file's sections".into());
            }
            if found.replace(start..end).is_some() {
                return Err("a section appears twice".into());
            }
        }
        found.ok_or_else(|| format!("no {} section", String::from_utf8_lossy(tag)))
    };
    let star_section = find(STAR_TAG)?;
    let tree = find(TREE_TAG)?;
    let entries = find(ENTRIES_TAG)?;
    let directory = find(DIRECTORY_TAG)?;
    if star_section.len() < 8 {
        return Err(truncated());
    }
    let n = usize::try_from(u64_at(star_section.start)).map_err(|_| truncated())?;
    let records = star_section.start + 8..star_section.end;
    if Some(records.len()) != n.checked_mul(STAR_BYTES) {
        return Err("star table has the wrong length".into());
    }
    if Some(tree.len()) != n.checked_mul(4) {
        return Err("star tree has the wrong length".into());
    }
    let pattern_count = entries.len() / crate::sorted::ENTRY_BYTES;
    if meta.format_version != SORTED_FORMAT_VERSION
        || n != meta.star_count
        || pattern_count != meta.pattern_count
        || meta.table_size != meta.pattern_count
    {
        return Err("counts disagree with metadata".into());
    }
    if n > MAX_STARS {
        return Err(format!(
            "{n} stars; format {SORTED_FORMAT_VERSION} holds at most {MAX_STARS}"
        ));
    }
    if !(2..=crate::pattern::MAX_BINS).contains(&meta.bins) {
        return Err(format!(
            "bins = {} outside 2..={}",
            meta.bins,
            crate::pattern::MAX_BINS
        ));
    }
    Ok(Layout3 {
        meta,
        records,
        tree,
        entries,
        directory,
    })
}

/// Opens a format 3 index from `source`. When the caller has verified the hash and set `checked`,
/// also checks the pattern entries and their directory and compares the tree order with the
/// order computed from the star vectors.
fn index3(source: Source, checked: bool) -> Result<Index, String> {
    let b = source.bytes();
    let stored = u64::from_le_bytes(b[b.len() - 8..].try_into().expect("8 bytes"));
    let layout = parse3(b)?;
    let stars = StarStore::in_place(source.clone(), layout.records, layout.tree)?;
    let patterns = SortedPatterns::new(source, layout.entries, layout.directory)?;
    if checked {
        patterns.check(stars.table().len())?;
        stars.check()?;
    }
    Ok(Index {
        meta: layout.meta,
        stars,
        patterns: Patterns::Sorted(patterns),
        content_hash: stored,
    })
}

/// Returns the format version if `head` contains the index signature and version field.
fn version_of(head: &[u8]) -> Option<u32> {
    (head.len() >= 12 && &head[..8] == MAGIC)
        .then(|| u32::from_le_bytes(head[8..12].try_into().expect("4 bytes")))
}

enum ParseError {
    Io(std::io::Error),
    Invalid(String),
}

struct Input<R> {
    r: R,
    left: u64,
}

impl<R: Read> Input<R> {
    fn fill(&mut self, out: &mut [u8]) -> Result<(), ParseError> {
        if self.left < out.len() as u64 {
            return Err(ParseError::Invalid("truncated".into()));
        }
        self.r.read_exact(out).map_err(ParseError::Io)?;
        self.left -= out.len() as u64;
        Ok(())
    }
    fn arr<const N: usize>(&mut self) -> Result<[u8; N], ParseError> {
        let mut b = [0u8; N];
        self.fill(&mut b)?;
        Ok(b)
    }
    fn u32(&mut self) -> Result<u32, ParseError> {
        self.arr().map(u32::from_le_bytes)
    }
    fn u64(&mut self) -> Result<u64, ParseError> {
        self.arr().map(u64::from_le_bytes)
    }
    fn room_for(&self, size: usize) -> usize {
        usize::try_from(self.left / size as u64).unwrap_or(usize::MAX)
    }
}

struct Head {
    meta: IndexMeta,
    stars: Vec<IndexStar>,
    slot_count: usize,
}

/// Everything before the slots: magic, version, metadata, star table and slot count.
fn parse_head<R: Read>(r: &mut Input<R>) -> Result<Head, ParseError> {
    let invalid = ParseError::Invalid;
    r.arr::<8>()?;
    let version = r.u32()?;
    if version != FORMAT_VERSION && version != 1 {
        return Err(invalid(format!(
            "format version {version}, this build reads {FORMAT_VERSION}"
        )));
    }
    let meta_len = r.u32()? as usize;
    if r.left < meta_len as u64 {
        return Err(invalid("truncated".into()));
    }
    let mut meta = vec![0u8; meta_len];
    r.fill(&mut meta)?;
    let meta: IndexMeta =
        serde_json::from_slice(&meta).map_err(|e| invalid(format!("metadata: {e}")))?;
    let n = r.u64()? as usize;
    let mut stars = Vec::with_capacity(n.min(r.room_for(36)));
    for _ in 0..n {
        let x = f64::from_le_bytes(r.arr()?);
        let y = f64::from_le_bytes(r.arr()?);
        let z = f64::from_le_bytes(r.arr()?);
        let mag = f32::from_le_bytes(r.arr()?);
        let id = r.u64()?;
        let pattern = if version >= 2 {
            r.arr::<1>()?[0] & 1 == 1
        } else {
            true
        };
        stars.push(IndexStar {
            vec: [x, y, z],
            mag,
            id,
            pattern,
        });
    }
    if n != meta.star_count {
        return Err(invalid("counts disagree with metadata".into()));
    }
    if !(2..=crate::pattern::MAX_BINS).contains(&meta.bins) {
        return Err(invalid(format!(
            "bins = {} outside 2..={}",
            meta.bins,
            crate::pattern::MAX_BINS
        )));
    }
    let slot_count = usize::try_from(r.u64()?)
        .map_err(|_| invalid("slot count does not fit in memory".into()))?;
    Ok(Head {
        meta,
        stars,
        slot_count,
    })
}

fn parse<R: Read>(r: &mut Input<R>, content_hash: u64) -> Result<Index, ParseError> {
    let invalid = ParseError::Invalid;
    let Head {
        meta,
        stars,
        slot_count: m,
    } = parse_head(r)?;
    let n = stars.len();
    let mut slots = Vec::with_capacity(m.min(r.room_for(SLOT_BYTES)));
    for _ in 0..m {
        let slot = decode_slot(&r.arr::<SLOT_BYTES>()?);
        if !slot.is_empty() && slot.stars.iter().any(|&i| i as usize >= n) {
            return Err(invalid(
                "pattern refers to a star outside the star table".into(),
            ));
        }
        slots.push(slot);
    }
    if r.left != 0 {
        return Err(invalid("trailing bytes after slot table".into()));
    }
    let table = PatternTable::from_slots(slots);
    if table.len() != meta.pattern_count {
        return Err(invalid("counts disagree with metadata".into()));
    }
    Ok(Index {
        meta,
        stars: StarStore::owned(stars),
        patterns: Patterns::Table(table),
        content_hash,
    })
}

impl Index {
    /// Writes pattern tables in format 2 and sorted patterns in format 3.
    pub fn write(&self, path: impl AsRef<Path>) -> Result<(), IndexFileError> {
        match &self.patterns {
            Patterns::Table(table) => write_file(path.as_ref(), |sink| emit(self, table, sink)),
            Patterns::Sorted(sorted) => write_file(path.as_ref(), |sink| {
                emit3(
                    &self.meta,
                    self.stars(),
                    sorted.entries().map(Ok),
                    sink,
                    std::io::Error::other,
                )
            }),
        }
    }

    pub fn read(path: impl AsRef<Path>) -> Result<Self, IndexFileError> {
        let path = path.as_ref();
        let io = |e| IndexFileError::Io(path.into(), e);
        let invalid = |s: &str| IndexFileError::Invalid(path.into(), s.into());
        let mut file = std::fs::File::open(path).map_err(io)?;
        let mut head = [0u8; 12];
        let got = file.read(&mut head).map_err(io)?;
        if version_of(&head[..got]) == Some(SORTED_FORMAT_VERSION) {
            drop(file);
            let bytes = std::fs::read(path).map_err(io)?;
            return Self::from_bytes(&bytes).map_err(|e| invalid(&e));
        }
        file.seek(SeekFrom::Start(0)).map_err(io)?;
        Self::read_table(path, file)
    }
}

/// Writes the bytes from `emit` to a temporary file beside `path`, appends their hash, and
/// renames the file into place.
pub(crate) fn write_file(
    path: &Path,
    emit: impl FnOnce(&mut dyn FnMut(&[u8]) -> std::io::Result<()>) -> std::io::Result<()>,
) -> Result<(), IndexFileError> {
    let (file, tmp) = fayde_core::fsutil::create_temp_beside(path)
        .map_err(|e| IndexFileError::Io(path.into(), e))?;
    let write = || -> std::io::Result<()> {
        let mut w = BufWriter::with_capacity(FILE_BUFFER, file);
        let mut h = Fnv::new();
        emit(&mut |bytes: &[u8]| {
            h.update(bytes);
            w.write_all(bytes)
        })?;
        w.write_all(&h.0.to_le_bytes())?;
        let file = w.into_inner().map_err(|e| e.into_error())?;
        file.sync_all()?;
        std::fs::rename(&tmp, path)
    };
    write().map_err(|e| {
        let _ = std::fs::remove_file(&tmp);
        match e
            .get_ref()
            .filter(|_| e.kind() == std::io::ErrorKind::Other)
        {
            Some(inner) => IndexFileError::Invalid(path.into(), inner.to_string()),
            None => IndexFileError::Io(path.into(), e),
        }
    })
}

impl Index {
    /// Reads a format 1 or 2 index from `file`, starting at the beginning.
    fn read_table(path: &Path, mut file: std::fs::File) -> Result<Self, IndexFileError> {
        let io = |e| IndexFileError::Io(path.into(), e);
        let invalid = |s: &str| IndexFileError::Invalid(path.into(), s.into());
        let len = file.metadata().map_err(io)?.len();
        if len < 8 + 8 {
            return Err(invalid("not a Fayde index file"));
        }
        let content = len - 8;
        let mut h = Fnv::new();
        let mut tail = [0u8; 8];
        {
            let mut r = BufReader::with_capacity(FILE_BUFFER, &mut file);
            let mut buf = vec![0u8; CHUNK];
            let mut left = content;
            while left > 0 {
                let n = left.min(CHUNK as u64) as usize;
                r.read_exact(&mut buf[..n]).map_err(io)?;
                if left == content && &buf[..8] != MAGIC {
                    return Err(invalid("not a Fayde index file"));
                }
                h.update(&buf[..n]);
                left -= n as u64;
            }
            r.read_exact(&mut tail).map_err(io)?;
        }
        if h.0 != u64::from_le_bytes(tail) {
            return Err(invalid("content hash mismatch (corrupted or truncated)"));
        }
        file.seek(SeekFrom::Start(0)).map_err(io)?;
        let mut input = Input {
            r: BufReader::with_capacity(FILE_BUFFER, file),
            left: content,
        };
        parse(&mut input, h.0).map_err(|e| match e {
            ParseError::Io(e) => io(e),
            ParseError::Invalid(s) => invalid(&s),
        })
    }

    /// Opens an index for solving and checks its layout. Processes that open the same file share
    /// its mapped pattern pages in the operating system's page cache. In format 3, the star table
    /// and its k-d tree also use the map. For formats 1 and 2, Fayde loads the star table and
    /// builds the tree on first use. The index reports the stored content hash. Call
    /// [`Index::verify`] to check it.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, IndexFileError> {
        let path = path.as_ref();
        let io = |e| IndexFileError::Io(path.into(), e);
        let invalid = |s: &str| IndexFileError::Invalid(path.into(), s.into());
        let file = std::fs::File::open(path).map_err(io)?;
        let len = file.metadata().map_err(io)?.len();
        if len < 8 + 8 {
            return Err(invalid("not a Fayde index file"));
        }
        let content = len - 8;
        let mut input = Input {
            r: BufReader::with_capacity(FILE_BUFFER, &file),
            left: content,
        };
        let mut head = [0u8; 12];
        input.r.read_exact(&mut head).map_err(io)?;
        match version_of(&head) {
            None => return Err(invalid("not a Fayde index file")),
            Some(SORTED_FORMAT_VERSION) => {
                drop(input);
                let mapped = MappedFile::new(&file, len).map_err(io)?;
                return index3(Source::Mapped(mapped), false).map_err(|e| invalid(&e));
            }
            Some(_) => {}
        }
        input.r.seek(SeekFrom::Start(0)).map_err(io)?;
        let head = parse_head(&mut input).map_err(|e| match e {
            ParseError::Io(e) => io(e),
            ParseError::Invalid(s) => invalid(&s),
        })?;
        let slot_bytes = (head.slot_count as u64).checked_mul(SLOT_BYTES as u64);
        match slot_bytes {
            Some(b) if b == input.left => {}
            Some(b) if b < input.left => return Err(invalid("trailing bytes after slot table")),
            _ => return Err(invalid("truncated")),
        }
        if head.slot_count != head.meta.table_size || head.meta.pattern_count > head.slot_count {
            return Err(invalid("counts disagree with metadata"));
        }
        let start =
            usize::try_from(content - input.left).map_err(|_| invalid("file too large to map"))?;
        drop(input);
        let mapped = MappedFile::new(&file, len).map_err(io)?;
        let tail: [u8; 8] = mapped.bytes()[content as usize..]
            .try_into()
            .expect("8 bytes");
        let slots =
            SlotBytes::new(mapped, start, head.slot_count).ok_or_else(|| invalid("truncated"))?;
        Ok(Index {
            patterns: Patterns::Table(PatternTable::mapped(slots, head.meta.pattern_count)),
            meta: head.meta,
            stars: StarStore::owned(head.stars),
            content_hash: u64::from_le_bytes(tail),
        })
    }

    /// Checks an index opened with [`Index::open`] as [`Index::read`] checks a file: the content
    /// hash, the pattern count, and the star numbers in every pattern. For format 3,
    /// it also checks the pattern order and key directory and compares the stored tree order with
    /// the order computed from the star vectors. For an index built or read into memory, it
    /// returns success immediately.
    pub fn verify(&self) -> Result<(), String> {
        let table = match &self.patterns {
            Patterns::Table(table) => table,
            Patterns::Sorted(sorted) => {
                let Some(file) = sorted.mapped_file() else {
                    return Ok(());
                };
                let bytes = file.bytes();
                let mut h = Fnv::new();
                for chunk in bytes[..bytes.len() - 8].chunks(CHUNK) {
                    h.update(chunk);
                }
                if h.0 != self.content_hash {
                    return Err("content hash mismatch (corrupted or truncated)".into());
                }
                sorted.check(self.stars().len())?;
                return self.stars.check();
            }
        };
        let Some(slots) = table.mapped_bytes() else {
            return Ok(());
        };
        let bytes = slots.file().bytes();
        let (content, _) = bytes.split_at(bytes.len() - 8);
        let mut h = Fnv::new();
        for chunk in content.chunks(CHUNK) {
            h.update(chunk);
        }
        if h.0 != self.content_hash {
            return Err("content hash mismatch (corrupted or truncated)".into());
        }
        let n = self.stars().len();
        let mut filled = 0usize;
        for slot in table.slots() {
            if slot.is_empty() {
                continue;
            }
            if slot.stars.iter().any(|&i| i as usize >= n) {
                return Err("pattern refers to a star outside the star table".into());
            }
            filled += 1;
        }
        if filled != self.meta.pattern_count {
            return Err("counts disagree with metadata".into());
        }
        Ok(())
    }

    pub fn from_bytes(bytes: &[u8]) -> Result<Self, String> {
        if bytes.len() < 8 + 8 || &bytes[..8] != MAGIC {
            return Err("not a Fayde index file".into());
        }
        let (content, tail) = bytes.split_at(bytes.len() - 8);
        let stored = u64::from_le_bytes(tail.try_into().expect("8 bytes"));
        let mut h = Fnv::new();
        h.update(content);
        if h.0 != stored {
            return Err("content hash mismatch (corrupted or truncated)".into());
        }
        if version_of(bytes) == Some(SORTED_FORMAT_VERSION) {
            return index3(Source::Owned(bytes.into()), true);
        }
        let mut input = Input {
            r: content,
            left: content.len() as u64,
        };
        parse(&mut input, h.0).map_err(|e| match e {
            ParseError::Io(e) => e.to_string(),
            ParseError::Invalid(s) => s,
        })
    }
}
