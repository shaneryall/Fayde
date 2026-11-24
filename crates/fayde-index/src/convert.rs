//! Converts a format 2 pattern table to format 3 while preserving its stars and patterns.
//!
//! For each filled slot, [`Entry::new`] recomputes the shape key from the stars. Conversion checks
//! that key against the slot's key check. [`Index::sorted`] sorts all entries in memory.
//! [`write_sorted`] sorts one batch at a time, writes each sorted run beside the output, and merges
//! the runs (Knuth 1998, *The Art of Computer Programming* vol. 3, 2nd ed., §5.4.1).
//! [`crate::build_sorted_from_catalog`] writes format 3 directly from a catalog.

use std::{
    cmp::Reverse,
    collections::BinaryHeap,
    fs::File,
    io::{self, BufReader, BufWriter, Read, Write},
    ops::Range,
    path::{Path, PathBuf},
};

use crate::{
    build::{Built, PatternLog},
    file::{emit3, write_file},
    pattern::{angle, edge_shape, key_check, PatternTable},
    sorted::{Entry, Order, ENTRY_BYTES},
    Index, IndexFileError, IndexMeta, IndexStar, Patterns, StarTable, SORTED_FORMAT_VERSION,
};

/// Size in bytes of a run record, which stores a `u64` key followed by the encoded entry.
const RUN_RECORD: usize = 8 + ENTRY_BYTES;
const RUN_BUFFER: usize = 1 << 20;

fn sorted_meta(meta: &IndexMeta) -> IndexMeta {
    IndexMeta {
        format_version: SORTED_FORMAT_VERSION,
        table_size: meta.pattern_count,
        ..meta.clone()
    }
}

/// Collects entries from filled slots in `slots` across `threads` workers, preserving slot order.
fn entries_of(
    index: &Index,
    table: &PatternTable,
    slots: Range<usize>,
    threads: usize,
) -> Result<Vec<Entry>, String> {
    let bins = index.meta.bins;
    let chunk = slots.len().div_ceil(threads.max(1)).max(1);
    let parts: Vec<Result<Vec<Entry>, String>> = std::thread::scope(|s| {
        let handles: Vec<_> = (slots.start..slots.end)
            .step_by(chunk)
            .map(|from| {
                let to = (from + chunk).min(slots.end);
                s.spawn(move || {
                    let mut out = Vec::new();
                    for i in from..to {
                        let slot = table.slot(i);
                        if slot.is_empty() {
                            continue;
                        }
                        let vecs = index.star_vectors(slot.stars).ok_or_else(|| {
                            format!("slot {i} refers to a star outside the star table")
                        })?;
                        let e = Entry::new(slot.stars, slot.largest, &vecs, bins);
                        if key_check(e.key) != slot.check {
                            return Err(format!(
                                "slot {i}: the key of its stars does not match its key check"
                            ));
                        }
                        out.push(e);
                    }
                    Ok(out)
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("entry thread"))
            .collect()
    });
    let parts = parts.into_iter().collect::<Result<Vec<_>, _>>()?;
    // Reserved first, so that memory holds the whole run and one part, not two copies of the run.
    let mut all = Vec::with_capacity(parts.iter().map(Vec::len).sum());
    for part in parts {
        all.extend(part);
    }
    Ok(all)
}

fn threads() -> usize {
    std::thread::available_parallelism().map_or(1, |n| n.get())
}

impl Index {
    /// Returns a format 3 index. Sorts a pattern table in memory or clones a format 3 index.
    pub fn sorted(&self) -> Result<Index, String> {
        let table = match &self.patterns {
            Patterns::Table(t) => t,
            Patterns::Sorted(_) => return Ok(self.clone()),
        };
        let mut entries = entries_of(self, table, 0..table.slot_count(), threads())?;
        entries.sort_unstable_by_key(Entry::order);
        let mut bytes = Vec::new();
        emit3(
            &sorted_meta(&self.meta),
            self.stars(),
            entries.into_iter().map(Ok),
            |b| {
                bytes.extend_from_slice(b);
                Ok::<(), String>(())
            },
            |e| e,
        )?;
        let hash = crate::file::fnv(&bytes);
        bytes.extend(hash.to_le_bytes());
        Index::from_bytes(&bytes)
    }
}

/// Buffered reader for one sorted run.
struct Run {
    r: BufReader<File>,
}

impl Run {
    fn next(&mut self) -> io::Result<Option<Entry>> {
        let mut b = [0u8; RUN_RECORD];
        match self.r.read_exact(&mut b) {
            Ok(()) => {}
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => return Ok(None),
            Err(e) => return Err(e),
        }
        let key = u64::from_le_bytes(b[..8].try_into().expect("8 bytes"));
        let entry: &[u8; ENTRY_BYTES] = b[8..].try_into().expect("ENTRY_BYTES bytes");
        Ok(Some(Entry::decode(entry, key)))
    }
}

/// Merges the sorted runs in index order.
struct Merge {
    runs: Vec<Run>,
    heads: BinaryHeap<Reverse<(Order, usize)>>,
    next: Vec<Option<Entry>>,
}

impl Merge {
    fn new(paths: &[PathBuf]) -> io::Result<Self> {
        let mut m = Self {
            runs: Vec::new(),
            heads: BinaryHeap::new(),
            next: Vec::new(),
        };
        for (i, p) in paths.iter().enumerate() {
            let mut run = Run {
                r: BufReader::with_capacity(RUN_BUFFER, File::open(p)?),
            };
            let first = run.next()?;
            if let Some(e) = &first {
                m.heads.push(Reverse((e.order(), i)));
            }
            m.runs.push(run);
            m.next.push(first);
        }
        Ok(m)
    }
}

impl Iterator for Merge {
    type Item = io::Result<Entry>;

    fn next(&mut self) -> Option<Self::Item> {
        let Reverse((_, i)) = self.heads.pop()?;
        let e = self.next[i].take().expect("a head has an entry");
        match self.runs[i].next() {
            Ok(Some(n)) => {
                self.heads.push(Reverse((n.order(), i)));
                self.next[i] = Some(n);
            }
            Ok(None) => {}
            Err(err) => return Some(Err(err)),
        }
        Some(Ok(e))
    }
}

/// Writes `index` to `path` in format 3. For a pattern table, `run_entries` sets the target
/// number of entries to sort in memory per run. The actual count depends on slot occupancy.
/// The merge reads temporary runs from a directory beside `path`, then cleans up the directory.
/// `progress` receives updates as the sort and merge proceed.
pub fn write_sorted(
    index: &Index,
    path: impl AsRef<Path>,
    run_entries: usize,
    progress: &mut dyn FnMut(&str),
) -> Result<(), IndexFileError> {
    let path = path.as_ref();
    let table = match &index.patterns {
        Patterns::Table(t) => t,
        Patterns::Sorted(_) => return index.write(path),
    };
    let slots = table.slot_count();
    let filled = index.meta.pattern_count.max(1);
    let per_run = (run_entries.max(1) as u128 * slots as u128 / filled as u128).max(1) as usize;
    let runs = (0..slots)
        .step_by(per_run)
        .map(|from| entries_of(index, table, from..(from + per_run).min(slots), threads()));
    write_runs(
        path,
        &sorted_meta(&index.meta),
        index.stars(),
        runs,
        progress,
    )
}

/// Writes a build to `path` in format 3, grouping whole pattern chunks into runs of at most
/// `run_entries` patterns.
pub(crate) fn write_built(
    built: Built,
    path: &Path,
    run_entries: usize,
    progress: &mut dyn FnMut(&str),
) -> Result<(), IndexFileError> {
    let Built {
        meta,
        stars,
        patterns,
    } = built;
    let bins = meta.bins;
    let per_run = (run_entries / PatternLog::CHUNK).max(1);
    let runs = patterns
        .chunks
        .chunks(per_run)
        .map(|group| Ok(entries_of_patterns(&stars, group, bins, threads())));
    write_runs(path, &sorted_meta(&meta), stars[..].into(), runs, progress)
}

/// Uses `threads` workers to compute entries from build patterns whose stars are in stored order.
fn entries_of_patterns(
    stars: &[IndexStar],
    chunks: &[Vec<[u32; 4]>],
    bins: u32,
    threads: usize,
) -> Vec<Entry> {
    let per_thread = chunks.len().div_ceil(threads.max(1)).max(1);
    let parts: Vec<Vec<Entry>> = std::thread::scope(|s| {
        let handles: Vec<_> = chunks
            .chunks(per_thread)
            .map(|mine| {
                s.spawn(move || {
                    let mut out = Vec::with_capacity(mine.iter().map(Vec::len).sum());
                    for &p in mine.iter().flatten() {
                        let vecs = p.map(|i| stars[i as usize].vec);
                        let largest = edge_shape(&vecs, angle).largest as f32;
                        out.push(Entry::new(p, largest, &vecs, bins));
                    }
                    out
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("entry thread"))
            .collect()
    });
    let mut all = Vec::with_capacity(parts.iter().map(Vec::len).sum());
    for part in parts {
        all.extend(part);
    }
    all
}

/// Sorts each batch and writes a run beside `path`. Merges the runs into a format 3 index with
/// `meta` and `stars`, then removes the run directory.
fn write_runs(
    path: &Path,
    meta: &IndexMeta,
    stars: StarTable<'_>,
    runs: impl Iterator<Item = Result<Vec<Entry>, String>>,
    progress: &mut dyn FnMut(&str),
) -> Result<(), IndexFileError> {
    let invalid = |s: String| IndexFileError::Invalid(path.into(), s);
    let io = |e| IndexFileError::Io(path.into(), e);
    let name = path
        .file_name()
        .map_or("index".into(), |n| n.to_string_lossy());
    let dir = path.with_file_name(format!(".{name}.runs-{}", std::process::id()));
    std::fs::create_dir(&dir).map_err(io)?;
    let result = (|| {
        let mut files = Vec::new();
        let mut written = 0usize;
        for (n, entries) in runs.enumerate() {
            let mut entries = entries.map_err(invalid)?;
            entries.sort_unstable_by_key(Entry::order);
            let run = dir.join(format!("run-{n:05}"));
            let mut w = BufWriter::with_capacity(RUN_BUFFER, File::create(&run).map_err(io)?);
            for e in &entries {
                w.write_all(&e.key.to_le_bytes()).map_err(io)?;
                w.write_all(&e.encode()).map_err(io)?;
            }
            w.into_inner().map_err(|e| io(e.into_error()))?;
            files.push(run);
            written += entries.len();
            progress(&format!(
                "sorted run {} ({} patterns, {written} of {})",
                n + 1,
                entries.len(),
                meta.pattern_count
            ));
        }
        progress(&format!("merging {} runs", files.len()));
        let merged = Merge::new(&files).map_err(io)?;
        write_file(path, |sink| {
            emit3(meta, stars, merged, sink, io::Error::other)
        })
    })();
    let _ = std::fs::remove_dir_all(&dir);
    result
}
