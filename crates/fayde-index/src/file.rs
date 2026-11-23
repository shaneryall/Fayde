//! The index file: writing, reading and checking it.
//!
//! The file holds the magic `FAYDEIDX`, the format version, the metadata as JSON, the star table,
//! the pattern-table slots and, last, the 64-bit FNV-1a hash of Fowler, Noll and Vo (Noll et al.
//! 2026, RFC 9923) over everything before it. Binary numbers are little-endian. A file is written
//! to a temporary file beside the target and renamed into place. Format versions 1 and 2 are
//! read; version 1 has no pattern flag, so every star is read as a pattern star.
//!
//! [`Index::read`] checks the hash, then copies the whole file into memory. [`Index::open`] reads
//! the metadata and star table, checks that the file is exactly as long as they say, and maps
//! the slots in place; [`Index::verify`] then checks the hash and every slot on request.

use std::{
    fmt,
    io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
};

use crate::{
    map::{MappedFile, SlotBytes},
    pattern::{decode_slot, PatternTable, SLOT_BYTES},
    Index, IndexMeta, IndexStar, FORMAT_VERSION,
};

const MAGIC: &[u8; 8] = b"FAYDEIDX";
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

fn emit<E>(index: &Index, mut sink: impl FnMut(&[u8]) -> Result<(), E>) -> Result<(), E> {
    let meta = serde_json::to_vec(&index.meta).expect("metadata serializes");
    let mut b: Vec<u8> = Vec::with_capacity(CHUNK + 64);
    b.extend_from_slice(MAGIC);
    b.extend(FORMAT_VERSION.to_le_bytes());
    b.extend((meta.len() as u32).to_le_bytes());
    b.extend(&meta);
    b.extend((index.stars.len() as u64).to_le_bytes());
    for s in &index.stars {
        for c in s.vec {
            b.extend(c.to_le_bytes());
        }
        b.extend(s.mag.to_le_bytes());
        b.extend(s.id.to_le_bytes());
        b.push(u8::from(s.pattern));
        if b.len() >= CHUNK {
            sink(&b)?;
            b.clear();
        }
    }
    b.extend((index.table.slot_count() as u64).to_le_bytes());
    for s in index.table.slots() {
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

pub(crate) fn content_hash(index: &Index) -> u64 {
    let mut h = Fnv::new();
    let hashed: Result<(), std::convert::Infallible> = emit(index, |bytes| {
        h.update(bytes);
        Ok(())
    });
    match hashed {
        Ok(()) => h.0,
        Err(never) => match never {},
    }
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
        stars,
        table,
        content_hash,
        tree: Default::default(),
    })
}

impl Index {
    pub fn write(&self, path: impl AsRef<Path>) -> Result<(), IndexFileError> {
        let path = path.as_ref();
        let (file, tmp) = fayde_core::fsutil::create_temp_beside(path)
            .map_err(|e| IndexFileError::Io(path.into(), e))?;
        let write = || -> std::io::Result<()> {
            let mut w = BufWriter::with_capacity(FILE_BUFFER, file);
            let mut h = Fnv::new();
            emit(self, |bytes| {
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
            IndexFileError::Io(path.into(), e)
        })
    }

    pub fn read(path: impl AsRef<Path>) -> Result<Self, IndexFileError> {
        let path = path.as_ref();
        let io = |e| IndexFileError::Io(path.into(), e);
        let invalid = |s: &str| IndexFileError::Invalid(path.into(), s.into());
        let mut file = std::fs::File::open(path).map_err(io)?;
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

    /// Opens an index for solving without copying its pattern slots into memory: they are read
    /// from a memory map of the file, so processes that open the same file share one copy in the
    /// operating system's page cache. The metadata and star table are read and checked, and the
    /// file length must match them exactly, but the content hash is not recomputed: the index
    /// reports the hash stored in the file. Call [`Index::verify`] to check it.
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
        let mut magic = [0u8; 8];
        input.r.read_exact(&mut magic).map_err(io)?;
        if &magic != MAGIC {
            return Err(invalid("not a Fayde index file"));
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
            table: PatternTable::mapped(slots, head.meta.pattern_count),
            meta: head.meta,
            stars: head.stars,
            content_hash: u64::from_le_bytes(tail),
            tree: Default::default(),
        })
    }

    /// Checks an index opened with [`Index::open`] as [`Index::read`] checks a file: the content
    /// hash over the whole file, every slot's stars inside the star table, and the number of
    /// filled slots. An index read into memory or built was checked already, and passes.
    pub fn verify(&self) -> Result<(), String> {
        let Some(slots) = self.table.mapped_bytes() else {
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
        let n = self.stars.len();
        let mut filled = 0usize;
        for slot in self.table.slots() {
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
