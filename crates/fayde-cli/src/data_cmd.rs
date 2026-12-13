//! `fayde data`: the data folder ([`fayde_api::data`]) and the downloads that fill it.
//!
//! `fayde data download` reads a data index (`fayde-data.json`) from a mirror, by default Fayde's
//! data release, and fetches one pack: a catalog file and its pattern tier set. It prints the
//! pack's notice (the catalog's license and credit) before anything else and saves it beside the
//! files. Each file arrives as `<name>.part`, resumes after an interruption, and becomes final
//! only once its length and its hash over every byte (64-bit FNV-1a) match the index, and its
//! catalog fingerprint or index content hash matches too. `fayde data pack` checks every file in
//! full ([`FcatCatalog::verify`], [`Index::verify`]) before it writes a data index and the files
//! under the names a release serves them by. `fayde data` shows what the folder holds.

use std::{
    collections::BTreeMap,
    io::Read,
    path::{Path, PathBuf},
};

use fayde_api::data::{self, Installed};
use fayde_catalog::{
    fcat::FcatCatalog,
    tiles::{self, TileCatalog, TileManifest},
    Catalog,
};
use fayde_index::{
    set::{self, SetManifest, TierEntry},
    Index,
};
use serde::{Deserialize, Serialize};

use crate::download::{curl_available, fetch, mb, size, with_suffix};

/// Where `fayde data download` reads the data index and the files it lists: the assets of
/// Fayde's data release.
pub(crate) const DEFAULT_DATA_MIRROR: &str =
    "https://github.com/shaneryall/Fayde/releases/download/data-1";
/// The data index's file name, on the mirror and in a folder that `fayde data pack` writes.
pub(crate) const DATA_INDEX: &str = "fayde-data.json";
/// The data index layout that this Fayde reads and writes.
const INDEX_VERSION: u32 = 1;

pub(crate) const HELP: &str = "fayde data [--dir <folder>]
fayde data download [<pack>] [--fov <lo>:<hi>] [--around <ra,dec,r>] [--dir <folder>]
                    [--mirror <url>] [--verify]
fayde data pack --catalog <file.fcat> --index <set folder> -o <folder> [--name <name>]
                [--description <text>] [--default]
fayde data pack --catalog <tile folder> -o <folder> [--name <name>] [--description <text>]

The data folder holds the catalogue and pattern tier sets that fayde solve uses when it is
given no --catalog or --index: FAYDE_DATA when set, else ~/Library/Application Support/fayde
(macOS), %LOCALAPPDATA%\\fayde (Windows), or $XDG_DATA_HOME/fayde or ~/.local/share/fayde
(Linux and others). fayde data shows what it holds, and --dir names another folder.

download  Fetches a pack, a catalogue and its tier set, from Fayde's data release or --mirror,
          into the data folder or --dir. It prints the catalogue's licence and credit before it
          downloads any file, and saves them beside the files. Each file is checked against the
          release's lengths and hashes. Run it again to resume; files already here are kept,
          and --verify reads them again in full first. --fov downloads only the tiers from lo
          to hi degrees; tiers already here stay. A pack in tiles, such as a deep catalogue
          for narrow images, takes --around ra,dec,radius (degrees) to download only the
          bands of declination that the region touches, with 0.5° to spare at each edge; run
          it again for another region.
          Without a pack name it fetches the release's default pack, or with --around its
          pack in tiles. Needs curl.
pack      Checks a catalogue file and a tier set built from it, or a catalogue in tiles
          (fayde catalog split) on its own, then writes a data index
          (fayde-data.json) and the files that a data release serves. A name holds letters,
          digits, '.', '_' and '-', and starts with a letter or digit. --default marks the
          pack, of a catalogue and tiers, that download fetches when given no name.

Data packs and their licences: docs/data.md.";

/// What a data release serves: its packs.
#[derive(Debug, Clone, Serialize, Deserialize)]
struct DataIndex {
    version: u32,
    packs: Vec<Pack>,
    #[serde(default)]
    tile_packs: Vec<TilePack>,
}

/// A catalogue in tiles, with the notice that goes with it. A download takes every band, or only
/// those that a region touches (`--around`).
#[derive(Debug, Clone, Serialize, Deserialize)]
struct TilePack {
    name: String,
    description: String,
    /// Lines printed before a download and saved beside the files: the license and credit.
    notice: Vec<String>,
    /// The tile set's folder in the data folder.
    folder: String,
    /// The tile set's manifest, with every band the release holds.
    set: TileManifest,
    /// Each tile's 64-bit FNV-1a hash over every byte ([`file_hash`]), by file name.
    file_hashes: BTreeMap<String, String>,
}

/// A catalog file and a tier set built from it, with the notice that goes with them.
#[derive(Debug, Clone, Serialize, Deserialize)]
struct Pack {
    name: String,
    description: String,
    #[serde(default)]
    default: bool,
    /// Lines printed before a download and saved beside the files: the license and credit.
    notice: Vec<String>,
    catalog: CatalogFile,
    tiers: TierFolder,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct CatalogFile {
    /// The file's name, in the release and in the data folder.
    file: String,
    bytes: u64,
    fingerprint: String,
    /// The release that the catalogue's identity gives, which its tier sets record. An index
    /// written before this field existed leaves it out; its tier sets record the fingerprint.
    #[serde(default)]
    release: String,
    /// The 64-bit FNV-1a hash of every byte of the file ([`file_hash`]).
    file_hash: String,
}

impl CatalogFile {
    /// The release that the catalogue's tier sets record: [`CatalogFile::release`], or for an
    /// index that leaves it out, the fingerprint.
    fn identity(&self) -> &str {
        if self.release.is_empty() {
            &self.fingerprint
        } else {
            &self.release
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct TierFolder {
    /// The tier set's folder in the data folder.
    folder: String,
    set: SetManifest,
    /// Each tier file's 64-bit FNV-1a hash over every byte ([`file_hash`]), by file name.
    file_hashes: BTreeMap<String, String>,
}

/// The 64-bit FNV-1a hash of every byte of the file at `path`, as 16 hexadecimal digits. It
/// covers what a catalog fingerprint or an index content hash leaves out, such as the manifest
/// and the cell table, so a download is checked byte for byte. FNV-1a finds damage, not
/// tampering; the release itself comes over HTTPS.
fn file_hash(path: &Path) -> Result<String, String> {
    let mut f = std::io::BufReader::with_capacity(
        1 << 20,
        std::fs::File::open(path).map_err(io_err(path))?,
    );
    let mut hash = 0xcbf2_9ce4_8422_2325u64;
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let n = f.read(&mut buf).map_err(io_err(path))?;
        if n == 0 {
            break;
        }
        for b in &buf[..n] {
            hash ^= u64::from(*b);
            hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    Ok(format!("{hash:016x}"))
}

/// The name a release serves a tier file by: the set's folder and the file, joined by a dot,
/// since a release holds no folders.
fn tier_asset(folder: &str, file: &str) -> String {
    format!("{folder}.{file}")
}

/// Whether `name` is a portable file name: at most 64 ASCII letters, digits, `.`, `_` and `-`,
/// starting with a letter or digit. Names in a downloaded index must pass, so that no file lands
/// outside the data folder, every name goes into a URL unchanged, and none reads as an option in
/// a printed command.
fn plain(name: &str) -> bool {
    name.len() <= 64
        && name.starts_with(|c: char| c.is_ascii_alphanumeric())
        && name
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-'))
}

/// Whether `hash` is a hash as an index writes it: 1 to 64 hexadecimal digits.
fn hex(hash: &str) -> bool {
    (1..=64).contains(&hash.len()) && hash.chars().all(|c| c.is_ascii_hexdigit())
}

/// Checks that a pack's names are portable and of the right kind, that its tier set is in the
/// layout this Fayde reads, was built from its catalog and holds at least one tier, and that the
/// index gives a hash for every file.
fn check_pack(pack: &Pack) -> Result<(), String> {
    let mut names = vec![
        pack.name.as_str(),
        pack.catalog.file.as_str(),
        pack.tiers.folder.as_str(),
    ];
    names.extend(pack.tiers.set.tiers.iter().map(|t| t.file.as_str()));
    if let Some(bad) = names.iter().find(|n| !plain(n)) {
        return Err(format!(
            "a pack names {bad:?}: a name holds only letters, digits, '.', '_' and '-', \
             starting with a letter or digit"
        ));
    }
    let set = &pack.tiers.set;
    let fail = |w: String| Err(format!("pack {}: {w}", pack.name));
    let text = [
        &set.catalog_name,
        &set.catalog_release,
        &pack.catalog.release,
        &pack.catalog.fingerprint,
        &pack.catalog.file_hash,
    ];
    if text.iter().any(|s| s.chars().any(char::is_control)) {
        return fail("its catalogue or tier set holds control characters".into());
    }
    let hashes = [&pack.catalog.fingerprint, &pack.catalog.file_hash]
        .into_iter()
        .chain(set.tiers.iter().map(|t| &t.content_hash))
        .chain(
            set.tiers
                .iter()
                .filter_map(|t| t.catalog_fingerprint.as_ref()),
        )
        .chain(pack.tiers.file_hashes.values());
    if !hashes.into_iter().all(|h| hex(h)) {
        return fail("it gives a hash that isn't hexadecimal".into());
    }
    if std::iter::once(&pack.description)
        .chain(&pack.notice)
        .any(|s| s.chars().any(char::is_control))
    {
        return fail("its description or notice holds control characters".into());
    }
    if !pack.catalog.file.ends_with(".fcat") {
        return fail(format!(
            "its catalogue {} is not an .fcat file",
            pack.catalog.file
        ));
    }
    if let Some(t) = set.tiers.iter().find(|t| !t.file.ends_with(".fidx")) {
        return fail(format!("its tier {} is not an .fidx file", t.file));
    }
    if set.version != set::MANIFEST_VERSION {
        return fail(format!(
            "its tier set has manifest version {}, this Fayde reads version {}",
            set.version,
            set::MANIFEST_VERSION
        ));
    }
    if set.catalog_release != pack.catalog.identity() {
        return fail(format!(
            "its tier set was built from catalogue release {}, not from {} ({})",
            set.catalog_release,
            pack.catalog.file,
            pack.catalog.identity()
        ));
    }
    if set.tiers.is_empty() {
        return fail("it holds no tiers".into());
    }
    match set
        .tiers
        .iter()
        .find(|t| !pack.tiers.file_hashes.contains_key(&t.file))
    {
        Some(t) => fail(format!("it gives no hash for {}", t.file)),
        None => Ok(()),
    }
}

fn io_err(path: &Path) -> impl Fn(std::io::Error) -> String + '_ {
    move |e| format!("{}: {e}", path.display())
}

/// The catalog at `path` as the index lists it: right length, stated fingerprint, and the name
/// and release that its tier set `set` was built from. With `full`, every byte is read and its
/// hash checked.
fn check_catalog(
    path: &Path,
    want: &CatalogFile,
    set: &SetManifest,
    full: bool,
) -> Result<(), String> {
    match size(path) {
        Some(n) if n == want.bytes => {}
        n => {
            return Err(format!(
                "{} is {} bytes, not {}",
                path.display(),
                n.unwrap_or(0),
                want.bytes
            ))
        }
    }
    let cat = FcatCatalog::open(path).map_err(|e| e.to_string())?;
    if cat.manifest().fingerprint != want.fingerprint {
        return Err(format!(
            "{} has fingerprint {}, not {}",
            path.display(),
            cat.manifest().fingerprint,
            want.fingerprint
        ));
    }
    let id = cat.id();
    if id.release != want.identity() || !id.name.eq_ignore_ascii_case(&set.catalog_name) {
        let why = if want.release.is_empty() {
            "the data release was made by an older Fayde, so its tiers would not pair with the \
             catalogue. Use a data release made by this version, or build tiers with fayde \
             index build --fov <lo>:<hi>"
        } else {
            "the data release doesn't match its own tier set"
        };
        return Err(format!(
            "{} is catalogue {:?} release {:?}, and the pack's tier set was built from {:?} \
             release {:?}: {why}",
            path.display(),
            id.name,
            id.release,
            set.catalog_name,
            want.identity()
        ));
    }
    drop(cat);
    if full {
        check_hash(path, &want.file_hash)?;
    }
    Ok(())
}

fn check_hash(path: &Path, want: &str) -> Result<(), String> {
    let found = file_hash(path)?;
    if found == want {
        Ok(())
    } else {
        Err(format!(
            "{} has hash {found}, not {want}: it is damaged",
            path.display()
        ))
    }
}

/// The tier at `path` as the index lists it: right length, stated content hash, and built from
/// the catalogue that its set `set` names. With `full`, every byte is read and its hash checked
/// against `file_hash`.
fn check_tier(
    path: &Path,
    set: &SetManifest,
    want: &TierEntry,
    file_hash: &str,
    full: bool,
) -> Result<(), String> {
    match size(path) {
        Some(n) if n == want.bytes => {}
        n => {
            return Err(format!(
                "{} is {} bytes, not {}",
                path.display(),
                n.unwrap_or(0),
                want.bytes
            ))
        }
    }
    let index = Index::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let meta = index.meta();
    if !meta.catalog_name.eq_ignore_ascii_case(&set.catalog_name)
        || meta.catalog_release != set.catalog_release
    {
        return Err(format!(
            "{} was built from {:?} release {:?}, not from {:?} release {:?}",
            path.display(),
            meta.catalog_name,
            meta.catalog_release,
            set.catalog_name,
            set.catalog_release
        ));
    }
    want.check_fov(&index)
        .map_err(|e| format!("{}: {e}", path.display()))?;
    let hash = set::hash_hex(index.content_hash());
    if hash != want.content_hash {
        return Err(format!(
            "{} has content hash {hash}, not {}",
            path.display(),
            want.content_hash
        ));
    }
    drop(index);
    if full {
        check_hash(path, file_hash)?;
    }
    Ok(())
}

/// The data folder: `--dir`, else [`data::data_dir`]. The text says where it came from.
fn folder(
    o: &std::collections::HashMap<String, String>,
) -> Result<(PathBuf, &'static str), String> {
    if let Some(d) = o.get("dir") {
        return Ok((PathBuf::from(d), "--dir"));
    }
    data::data_dir()
        .map(|d| (d.path, if d.from_env { "FAYDE_DATA" } else { "default" }))
        .ok_or_else(|| {
            "no data folder: set FAYDE_DATA to a folder, or give --dir <folder>".to_string()
        })
}

fn read_index(path: &Path) -> Result<DataIndex, String> {
    let text = std::fs::read_to_string(path).map_err(io_err(path))?;
    parse_index(&text, path)
}

#[cfg(feature = "fuzzing")]
pub fn check_data_index(text: &str) -> Result<(), String> {
    parse_index(text, Path::new(DATA_INDEX)).map(|_| ())
}

fn parse_index(text: &str, path: &Path) -> Result<DataIndex, String> {
    let index: DataIndex = serde_json::from_str(text)
        .map_err(|e| format!("{}: not a Fayde data index ({e})", path.display()))?;
    if index.version != INDEX_VERSION {
        return Err(format!(
            "{}: data index version {}, this Fayde reads version {INDEX_VERSION}; update Fayde",
            path.display(),
            index.version
        ));
    }
    let check = || -> Result<(), String> {
        index.packs.iter().try_for_each(check_pack)?;
        index.tile_packs.iter().try_for_each(check_tile_pack)?;
        let names: Vec<&str> = index
            .packs
            .iter()
            .map(|p| p.name.as_str())
            .chain(index.tile_packs.iter().map(|p| p.name.as_str()))
            .collect();
        let places: Vec<&str> = index
            .packs
            .iter()
            .flat_map(|p| [p.catalog.file.as_str(), p.tiers.folder.as_str()])
            .chain(index.tile_packs.iter().map(|p| p.folder.as_str()))
            .collect();
        for (what, list) in [("pack", names), ("file or folder", places)] {
            let mut lower: Vec<String> = list.iter().map(|n| n.to_ascii_lowercase()).collect();
            lower.sort_unstable();
            if let Some(w) = lower.windows(2).find(|w| w[0] == w[1]) {
                return Err(format!("two packs name the {what} {:?}", w[0]));
            }
        }
        Ok(())
    };
    check().map_err(|e| format!("{}: {e}; refusing the data index", path.display()))?;
    Ok(index)
}

fn parse_fov(v: &str) -> Result<(f64, f64), String> {
    let bad = || format!("--fov {v}: give <lo>:<hi> in degrees, for example 0.7:3");
    let (lo, hi) = v.split_once(':').ok_or_else(bad)?;
    let lo: f64 = lo.trim().parse().map_err(|_| bad())?;
    let hi: f64 = hi.trim().parse().map_err(|_| bad())?;
    if !(lo > 0.0 && hi >= lo) {
        return Err(bad());
    }
    Ok((lo, hi))
}

/// Checks a tile pack as [`check_pack`] checks a pack: portable names, `.fcat` tiles, a manifest
/// this Fayde reads ([`TileManifest::validate`]) that names the pack, a hash for every tile, and
/// no control characters.
fn check_tile_pack(pack: &TilePack) -> Result<(), String> {
    let set = &pack.set;
    let mut names = vec![pack.name.as_str(), pack.folder.as_str()];
    names.extend(set.tiles.iter().map(|t| t.file.as_str()));
    if let Some(bad) = names.iter().find(|n| !plain(n)) {
        return Err(format!(
            "a pack names {bad:?}: a name holds only letters, digits, '.', '_' and '-', \
             starting with a letter or digit"
        ));
    }
    let fail = |w: String| Err(format!("pack {}: {w}", pack.name));
    let text = std::iter::once(&pack.description)
        .chain(&pack.notice)
        .chain(pack.file_hashes.values());
    if text.into_iter().any(|s| s.chars().any(char::is_control)) {
        return fail("its text holds control characters".into());
    }
    if !pack.file_hashes.values().all(|h| hex(h)) || !set.tiles.iter().all(|t| hex(&t.fingerprint))
    {
        return fail("it gives a hash that isn't hexadecimal".into());
    }
    if set.version != tiles::VERSION {
        return fail(format!(
            "its tiles have manifest version {}, this Fayde reads version {}",
            set.version,
            tiles::VERSION
        ));
    }
    set.validate().or_else(fail)?;
    if set.pack != pack.name {
        return fail(format!("its tiles name pack {:?}", set.pack));
    }
    if set.tiles.is_empty() {
        return fail("it holds no tiles".into());
    }
    if let Some(t) = set.tiles.iter().find(|t| !t.file.ends_with(".fcat")) {
        return fail(format!("its tile {} is not an .fcat file", t.file));
    }
    match set
        .tiles
        .iter()
        .find(|t| !pack.file_hashes.contains_key(&t.file))
    {
        Some(t) => fail(format!("it gives no hash for {}", t.file)),
        None => Ok(()),
    }
}

/// The tile at `path` as the release lists it: right length, the set's catalogue name and
/// release, and the stated fingerprint, and with `full`, its hash over every byte.
fn check_tile(
    path: &Path,
    set: &TileManifest,
    want: &tiles::Tile,
    file_hash: &str,
    full: bool,
) -> Result<(), String> {
    match size(path) {
        Some(n) if n == want.bytes => {}
        n => {
            return Err(format!(
                "{} is {} bytes, not {}",
                path.display(),
                n.unwrap_or(0),
                want.bytes
            ))
        }
    }
    let cat = FcatCatalog::open(path).map_err(|e| e.to_string())?;
    let m = cat.manifest();
    if m.fingerprint != want.fingerprint || m.name != set.name || m.release != set.release {
        return Err(format!(
            "{} holds {:?} {:?} with fingerprint {}, not {:?} {:?} with {}",
            path.display(),
            m.name,
            m.release,
            m.fingerprint,
            set.name,
            set.release,
            want.fingerprint
        ));
    }
    drop(cat);
    if full {
        check_hash(path, file_hash)?;
    }
    Ok(())
}

/// `ra,dec,radius` in degrees.
fn parse_around(v: &str) -> Result<(f64, f64, f64), String> {
    let bad = || format!("--around {v}: give ra,dec,radius in degrees, for example 150,2,1");
    let parts: Vec<f64> = v
        .split(',')
        .map(|s| s.trim().parse().map_err(|_| bad()))
        .collect::<Result<_, _>>()?;
    match parts[..] {
        [ra, dec, r]
            if (-90.0..=90.0).contains(&dec) && r > 0.0 && r <= 180.0 && ra.is_finite() =>
        {
            Ok((ra.rem_euclid(360.0), dec, r))
        }
        _ => Err(bad()),
    }
}

/// How far beyond a region `--around` reaches for bands, in degrees: a cone at the region's
/// edge and the motion of fast stars across a band edge. Fayde choice.
const AROUND_MARGIN_DEG: f64 = 0.5;

#[allow(clippy::too_many_arguments)]
fn download_tiles(
    dir: &Path,
    from: &str,
    mirror: &str,
    pack: &TilePack,
    around: Option<(f64, f64, f64)>,
    full_check: bool,
) -> Result<(), String> {
    check_tile_pack(pack)?;
    let set = &pack.set;
    let bands = match around {
        Some((_, dec, r)) => {
            set.band_of((dec - r - AROUND_MARGIN_DEG).max(-90.0))
                ..=set.band_of((dec + r + AROUND_MARGIN_DEG).min(90.0))
        }
        None => 0..=set.bands() - 1,
    };
    let wanted: Vec<&tiles::Tile> = set
        .tiles
        .iter()
        .filter(|t| bands.contains(&t.band))
        .collect();
    if let Some((ra, dec, r)) = around {
        if bands.clone().any(|b| !set.holds(b)) {
            return Err(format!(
                "pack {} lacks some of the bands within {r}° of RA {ra}°, Dec {dec}°: the \
                 release doesn't cover that region",
                pack.name
            ));
        }
    }
    let folder = dir.join(&pack.folder);
    let hash_of = |t: &tiles::Tile| pack.file_hashes[&t.file].clone();
    if full_check {
        eprintln!("Checking the files already here in full");
    }
    let need: Vec<&tiles::Tile> = wanted
        .iter()
        .copied()
        .filter(|t| check_tile(&folder.join(&t.file), set, t, &hash_of(t), full_check).is_err())
        .collect();
    let bytes: u64 = need.iter().map(|t| t.bytes).sum();
    eprintln!("{}: {}", pack.name, pack.description);
    eprintln!("Data folder ({from}): {}", dir.display());
    if let Some((ra, dec, r)) = around {
        let (lo, _) = set.band_range(*bands.start());
        let (_, hi) = set.band_range(*bands.end());
        let held = match wanted.len() {
            1 => "1 band".to_string(),
            n => format!("{n} bands"),
        };
        eprintln!(
            "Region RA {ra}°, Dec {dec}°, radius {r}°: declinations {lo}° to {hi}°, {held} with \
             stars"
        );
    }
    if bytes == 0 {
        eprintln!("Everything is already here.");
    } else {
        eprintln!(
            "To download: {}, {} of {} tiles from {mirror}",
            mb(bytes),
            need.len(),
            wanted.len()
        );
    }
    if !pack.notice.is_empty() {
        eprintln!();
        for line in &pack.notice {
            eprintln!("  {line}");
        }
        eprintln!();
    }
    let notice_path = dir.join(format!("{}-NOTICE.txt", pack.name));
    let notice = format!(
        "{}\n\n{}\n\nDownloaded from {mirror}\n",
        pack.description,
        pack.notice.join("\n")
    );
    std::fs::write(&notice_path, notice).map_err(io_err(&notice_path))?;
    std::fs::create_dir_all(&folder).map_err(io_err(&folder))?;
    let t0 = std::time::Instant::now();
    for (k, t) in need.iter().enumerate() {
        let target = folder.join(&t.file);
        let part = with_suffix(&target, ".part");
        eprintln!(
            "[{}/{}] {}: downloading {}",
            k + 1,
            need.len(),
            t.file,
            mb(t.bytes)
        );
        fetch(
            &format!("{mirror}/{}", tier_asset(&pack.folder, &t.file)),
            &part,
            &|p| {
                check_tile(p, set, t, &hash_of(t), true)?;
                std::fs::rename(p, &target).map_err(io_err(&target))
            },
        )?;
    }
    let mut local = set.clone();
    local
        .tiles
        .retain(|t| check_tile(&folder.join(&t.file), set, t, &hash_of(t), false).is_ok());
    local.write(&folder).map_err(io_err(&folder))?;
    if data::installed(dir).is_none() {
        data::write_installed(
            dir,
            &Installed {
                pack: pack.name.clone(),
                catalog: pack.folder.clone(),
                tiers: String::new(),
                source: mirror.to_string(),
            },
        )
        .map_err(io_err(dir))?;
    }
    if bytes > 0 {
        eprintln!("Done in {:.0} s.", t0.elapsed().as_secs_f64());
    }
    hint_data_env(dir, from);
    crate::out(&status_text(dir, from)?)
}

fn download(args: &[&str]) -> Result<(), String> {
    let (name, rest) = match args.split_first() {
        Some((first, rest)) if !first.starts_with('-') => (Some(*first), rest),
        _ => (None, args),
    };
    let o = crate::options(rest, &["fov", "around", "dir", "mirror"], &["verify"])?;
    let full_check = o.contains_key("verify");
    let around = o.get("around").map(|v| parse_around(v)).transpose()?;
    let (dir, from) = folder(&o)?;
    let mirror = o
        .get("mirror")
        .map_or(DEFAULT_DATA_MIRROR, String::as_str)
        .trim_end_matches('/')
        .to_string();
    let fov = o.get("fov").map(|v| parse_fov(v)).transpose()?;
    if !curl_available() {
        return Err(
            "fayde data download runs curl, which was not found. curl is part of macOS, \
             Windows 10 and later, and most Linux systems; install it and run the command again"
                .into(),
        );
    }
    std::fs::create_dir_all(&dir).map_err(io_err(&dir))?;

    let index_part = dir.join(format!(".{DATA_INDEX}.part"));
    let _ = std::fs::remove_file(&index_part);
    fetch(&format!("{mirror}/{DATA_INDEX}"), &index_part, &|p| {
        read_index(p).map(|_| ())
    })
    .map_err(|e| {
        format!(
            "could not read the list of data packs at {mirror}/{DATA_INDEX}: {e}\nCheck the \
             connection, or give --mirror with a folder or server that holds a data release"
        )
    })?;
    let index = read_index(&index_part);
    let _ = std::fs::remove_file(&index_part);
    let index = index?;
    let tile_pack = match name {
        Some(n) => index.tile_packs.iter().find(|p| p.name == n),
        None if around.is_some() => match index.tile_packs.as_slice() {
            [one] => Some(one),
            [] => return Err(format!("{mirror} has no pack in tiles for --around")),
            many => {
                return Err(format!(
                    "{mirror} has several packs in tiles; name one: {}",
                    many.iter()
                        .map(|p| p.name.as_str())
                        .collect::<Vec<_>>()
                        .join(", ")
                ))
            }
        },
        None => None,
    };
    if let Some(tp) = tile_pack {
        if fov.is_some() {
            return Err(format!(
                "pack {} is in tiles: give --around, not --fov",
                tp.name
            ));
        }
        return download_tiles(&dir, from, &mirror, tp, around, full_check);
    }
    if around.is_some() {
        return Err(
            "--around takes a pack in tiles; the pack named has a single catalogue file \
                    and tiers: leave out --around"
                .into(),
        );
    }
    let pack = match name {
        Some(n) => index.packs.iter().find(|p| p.name == n).ok_or_else(|| {
            format!(
                "{mirror} has no pack '{n}'; it has: {}",
                index
                    .packs
                    .iter()
                    .map(|p| p.name.as_str())
                    .chain(index.tile_packs.iter().map(|p| p.name.as_str()))
                    .collect::<Vec<_>>()
                    .join(", ")
            )
        })?,
        None => index
            .packs
            .iter()
            .find(|p| p.default)
            .or(index.packs.first())
            .ok_or_else(|| format!("{mirror} lists no packs"))?,
    };
    check_pack(pack)?;
    let hash_of = |t: &TierEntry| pack.tiers.file_hashes[&t.file].clone();
    // Match the rounding margin for three-decimal tier fields in set::tier_fovs.
    let in_range = |t: &&TierEntry| {
        fov.is_none_or(|(lo, hi)| t.fov_deg >= lo * 0.995 && t.fov_deg <= hi * 1.005)
    };
    let wanted: Vec<&TierEntry> = pack.tiers.set.tiers.iter().filter(in_range).collect();
    if wanted.is_empty() {
        return Err(format!(
            "no tier of {} lies in --fov {}; its tiers are {}",
            pack.name,
            o.get("fov").map_or("", String::as_str),
            pack.tiers
                .set
                .tiers
                .iter()
                .map(|t| format!("{:.3}°", t.fov_deg))
                .collect::<Vec<_>>()
                .join(", ")
        ));
    }

    let cat_path = dir.join(&pack.catalog.file);
    let tier_dir = dir.join(&pack.tiers.folder);
    if full_check {
        eprintln!("Checking the files already here in full");
    }
    let need_catalog =
        check_catalog(&cat_path, &pack.catalog, &pack.tiers.set, full_check).is_err();
    let need_tiers: Vec<&TierEntry> = wanted
        .iter()
        .copied()
        .filter(|t| {
            check_tier(
                &tier_dir.join(&t.file),
                &pack.tiers.set,
                t,
                &hash_of(t),
                full_check,
            )
            .is_err()
        })
        .collect();
    let bytes = if need_catalog { pack.catalog.bytes } else { 0 }
        + need_tiers.iter().map(|t| t.bytes).sum::<u64>();

    eprintln!("{}: {}", pack.name, pack.description);
    eprintln!("Data folder ({from}): {}", dir.display());
    if bytes == 0 {
        eprintln!("Everything is already here.");
    } else {
        eprintln!(
            "To download: {}{}{} from {mirror}",
            mb(bytes),
            if need_catalog { ", the catalogue" } else { "" },
            match need_tiers.len() {
                0 => String::new(),
                n => format!(", {n} of {} tiers", wanted.len()),
            }
        );
    }
    if !pack.notice.is_empty() {
        eprintln!();
        for line in &pack.notice {
            eprintln!("  {line}");
        }
        eprintln!();
    }
    let notice_path = dir.join(format!("{}-NOTICE.txt", pack.name));
    let notice = format!(
        "{}\n\n{}\n\nDownloaded from {mirror}\n",
        pack.description,
        pack.notice.join("\n")
    );
    std::fs::write(&notice_path, notice).map_err(io_err(&notice_path))?;

    let t0 = std::time::Instant::now();
    if need_catalog {
        let part = with_suffix(&cat_path, ".part");
        eprintln!(
            "{}: downloading {}",
            pack.catalog.file,
            mb(pack.catalog.bytes)
        );
        fetch(&format!("{mirror}/{}", pack.catalog.file), &part, &|p| {
            check_catalog(p, &pack.catalog, &pack.tiers.set, true)?;
            std::fs::rename(p, &cat_path).map_err(io_err(&cat_path))
        })?;
    }
    std::fs::create_dir_all(&tier_dir).map_err(io_err(&tier_dir))?;
    for (k, t) in need_tiers.iter().enumerate() {
        let target = tier_dir.join(&t.file);
        let part = with_suffix(&target, ".part");
        eprintln!(
            "[{}/{}] {}: downloading {}",
            k + 1,
            need_tiers.len(),
            t.file,
            mb(t.bytes)
        );
        fetch(
            &format!("{mirror}/{}", tier_asset(&pack.tiers.folder, &t.file)),
            &part,
            &|p| {
                check_tier(p, &pack.tiers.set, t, &hash_of(t), true)?;
                std::fs::rename(p, &target).map_err(io_err(&target))
            },
        )?;
    }

    let mut manifest = pack.tiers.set.clone();
    manifest.tiers.retain(|t| {
        check_tier(
            &tier_dir.join(&t.file),
            &pack.tiers.set,
            t,
            &hash_of(t),
            false,
        )
        .is_ok()
    });
    manifest.write(&tier_dir).map_err(|e| e.to_string())?;
    data::write_installed(
        &dir,
        &Installed {
            pack: pack.name.clone(),
            catalog: pack.catalog.file.clone(),
            tiers: pack.tiers.folder.clone(),
            source: mirror.clone(),
        },
    )
    .map_err(io_err(&dir))?;
    if bytes > 0 {
        eprintln!("Done in {:.0} s.", t0.elapsed().as_secs_f64());
    }
    hint_data_env(&dir, from);
    status_text(&dir, from).map(|s| crate::out(&s))?
}

/// After a download to `--dir`, the command that points solves at that folder, unless they
/// already look there.
fn hint_data_env(dir: &Path, from: &str) {
    let same = |a: &Path, b: &Path| match (std::fs::canonicalize(a), std::fs::canonicalize(b)) {
        (Ok(a), Ok(b)) => a == b,
        _ => false,
    };
    let looked_in = data::data_dir().is_some_and(|d| same(&d.path, dir));
    if from == "--dir" && !looked_in {
        let at = std::path::absolute(dir).unwrap_or(dir.to_path_buf());
        let set = if cfg!(windows) {
            format!("$env:FAYDE_DATA = \"{}\"", at.display())
        } else {
            format!("export FAYDE_DATA=\"{}\"", at.display())
        };
        eprintln!(
            "Solves look in another data folder. To use this one, set FAYDE_DATA:\n    {set}"
        );
    }
}

/// A catalog's name with its release, unless the name already holds it ("Gaia DR3").
fn title(name: &str, release: &str) -> String {
    if release.is_empty() || name.contains(release) {
        name.to_string()
    } else {
        format!("{name} {release}")
    }
}

/// The image diagonals, in degrees, that tiers from `lo` to `hi` degrees serve.
fn diagonals(lo: f64, hi: f64) -> String {
    format!("{lo:.2}° to {:.2}°", 2.0 * hi)
}

/// One line for each tier set in `dir` that serves catalogue `id`, which joins `used`.
fn tier_set_lines(
    dir: &Path,
    sets: &[(PathBuf, SetManifest)],
    id: &fayde_catalog::CatalogId,
    used: &mut Vec<PathBuf>,
    lines: &mut Vec<String>,
) {
    for set_path in data::tier_sets_for(dir, id) {
        used.push(set_path.clone());
        let Some((_, sm)) = sets.iter().find(|(p, _)| *p == set_path) else {
            continue;
        };
        let folder = set_path
            .file_name()
            .map_or(String::new(), |n| n.to_string_lossy().into_owned());
        let bytes: u64 = sm.tiers.iter().map(|t| t.bytes).sum();
        match data::tier_range(sm) {
            Some((lo, hi)) => {
                let tiers = if sm.tiers.len() == 1 {
                    format!("1 tier at {lo:.3}°")
                } else {
                    format!("{} tiers from {lo:.3}° to {hi:.3}°", sm.tiers.len())
                };
                lines.push(format!(
                    "  tier set {folder}: {tiers}, {}, for images whose diagonal is {}",
                    mb(bytes),
                    diagonals(lo, hi)
                ));
            }
            None => lines.push(format!("  tier set {folder}: no tiers")),
        }
    }
}

fn status_text(dir: &Path, from: &str) -> Result<String, String> {
    let mut lines = vec![format!("Data folder ({from}): {}", dir.display())];
    let catalogs = data::catalogs(dir);
    let sets = data::tier_sets(dir);
    if catalogs.is_empty() {
        lines.push("No catalogue here yet. To get one, run: fayde data download".into());
    }
    let default = match data::default_catalog(dir) {
        Ok(d) => d,
        Err(e) => {
            lines.push(format!("Note: {e}"));
            None
        }
    };
    let env_catalog = ["FAYDE_CATALOG", "FAYDE_UCAC4"].iter().find_map(|v| {
        std::env::var(v)
            .ok()
            .filter(|s| !s.trim().is_empty())
            .map(|s| (*v, s))
    });
    if let Some((var, path)) = &env_catalog {
        lines.push(format!(
            "Note: {var} names {path}; commands use it instead of the catalogue here"
        ));
    }
    let mut used = Vec::new();
    for path in &catalogs {
        let name = path
            .file_name()
            .map_or(String::new(), |n| n.to_string_lossy().into_owned());
        let mark = if default.as_ref() == Some(path) {
            "  (used when no --catalog is given)"
        } else {
            ""
        };
        lines.push(String::new());
        if tiles::is_tile_set(path) {
            lines.push(format!("Catalogue {name}/ in tiles{mark}"));
            match TileCatalog::open(path) {
                Ok(c) => {
                    let m = c.manifest();
                    let stars: u64 = m.tiles.iter().map(|t| t.stars).sum();
                    let bytes: u64 = m.tiles.iter().map(|t| t.bytes).sum();
                    let depth = m
                        .mag_limit
                        .map_or(String::new(), |l| format!(" to magnitude {l}"));
                    lines.push(format!(
                        "  {}, {stars} stars{depth}, {} of {} bands of declination, {}",
                        title(&m.name, &m.release),
                        m.tiles.len() + m.empty.len(),
                        m.bands(),
                        mb(bytes)
                    ));
                    if !m.license.is_empty() {
                        lines.push(format!("  licence: {}", m.license));
                    }
                    tier_set_lines(dir, &sets, &c.id(), &mut used, &mut lines);
                }
                Err(e) => lines.push(format!("  unreadable: {e}")),
            }
            continue;
        }
        lines.push(format!("Catalogue {name}{mark}"));
        let cat = match FcatCatalog::open(path) {
            Ok(c) => c,
            Err(e) => {
                lines.push(format!("  unreadable: {e}"));
                continue;
            }
        };
        let m = cat.manifest();
        let mut what = title(&m.name, &m.release);
        what.push_str(&format!(", {} stars", m.stars));
        if let Some(l) = m.mag_limit {
            what.push_str(&format!(" to magnitude {l}"));
        }
        lines.push(format!("  {what}, {}", mb(size(path).unwrap_or(0))));
        if !m.license.is_empty() {
            lines.push(format!("  licence: {}", m.license));
        }
        tier_set_lines(dir, &sets, &cat.id(), &mut used, &mut lines);
    }
    let unused: Vec<String> = sets
        .iter()
        .filter(|(p, _)| !used.contains(p))
        .map(|(p, m)| {
            format!(
                "  {} (built from {} {})",
                p.file_name()
                    .map_or(String::new(), |n| n.to_string_lossy().into_owned()),
                m.catalog_name,
                m.catalog_release
            )
        })
        .collect();
    if !unused.is_empty() {
        lines.push(String::new());
        lines.push("Tier sets for no catalogue here:".into());
        lines.extend(unused);
    }
    if let Some(i) = data::installed(dir) {
        let notice = dir.join(format!("{}-NOTICE.txt", i.pack));
        if notice.is_file() {
            lines.push(String::new());
            lines.push(format!("Licence and credit: {}", notice.display()));
        }
    }
    if default.is_some() && env_catalog.is_none() {
        lines.push(String::new());
        lines.push(
            "fayde solve uses the catalogue marked above and its tier sets when given no \
             --catalog or --index:\n    fayde solve --image FRAME.fits -o FRAME.wcs"
                .into(),
        );
    }
    Ok(lines.join("\n"))
}

fn status(args: &[&str]) -> Result<(), String> {
    let o = crate::options(args, &["dir"], &[])?;
    let (dir, from) = folder(&o)?;
    crate::out(&status_text(&dir, from)?)
}

/// Places `from` at `to`: a hard link when the file system allows one, a copy otherwise. Leaves
/// `to` alone when it already is `from`.
fn place(from: &Path, to: &Path) -> Result<(), String> {
    if let (Ok(a), Ok(b)) = (std::fs::canonicalize(from), std::fs::canonicalize(to)) {
        if a == b {
            return Ok(());
        }
    }
    let _ = std::fs::remove_file(to);
    if std::fs::hard_link(from, to).is_ok() {
        return Ok(());
    }
    std::fs::copy(from, to)
        .map(|_| ())
        .map_err(|e| format!("{} → {}: {e}", from.display(), to.display()))
}

fn pack(args: &[&str]) -> Result<(), String> {
    let o = crate::options(
        args,
        &["catalog", "index", "o", "output", "name", "description"],
        &["default"],
    )?;
    let usage = "usage: fayde data pack --catalog <file.fcat> --index <set folder> -o <folder>";
    let cat_path = Path::new(o.get("catalog").ok_or(usage)?);
    let out_dir = PathBuf::from(o.get("o").or_else(|| o.get("output")).ok_or(usage)?);
    if tiles::is_tile_set(cat_path) {
        if o.contains_key("index") {
            return Err("a pack in tiles holds the catalogue alone: leave out --index".into());
        }
        if o.contains_key("default") {
            return Err(
                "--default marks the pack of a catalogue and its tiers; fayde data download \
                 --around picks the pack in tiles: leave out --default"
                    .into(),
            );
        }
        return pack_tiles(&o, cat_path, &out_dir);
    }
    let set_dir = Path::new(o.get("index").ok_or(usage)?);
    let cat = FcatCatalog::open(cat_path).map_err(|e| e.to_string())?;
    eprintln!("checking {}", cat_path.display());
    cat.verify().map_err(|e| e.to_string())?;
    let m = cat.manifest().clone();
    let id = cat.id();
    let set_manifest = SetManifest::read(set_dir).map_err(|e| e.to_string())?;
    if !set_manifest.catalog_name.eq_ignore_ascii_case(&id.name)
        || set_manifest.catalog_release != id.release
    {
        return Err(format!(
            "{} was built from {} {}, not from {} ({} {})",
            set_dir.display(),
            set_manifest.catalog_name,
            set_manifest.catalog_release,
            cat_path.display(),
            id.name,
            id.release
        ));
    }
    let mut file_hashes = BTreeMap::new();
    for t in &set_manifest.tiers {
        eprintln!("checking {}", t.file);
        let index = set_manifest
            .open_tier(set_dir, t)
            .map_err(|e| e.to_string())?;
        index.verify().map_err(|e| format!("{}: {e}", t.file))?;
        drop(index);
        file_hashes.insert(t.file.clone(), file_hash(&set_dir.join(&t.file))?);
    }
    let name = o.get("name").cloned().unwrap_or_else(|| {
        cat_path
            .file_stem()
            .map_or("pack".into(), |s| s.to_string_lossy().into_owned())
    });
    let mut notice = Vec::new();
    let title = title(&m.name, &m.release);
    if !m.license.is_empty() {
        notice.push(format!("{title} data are licensed {}.", m.license));
    }
    if !m.credit.is_empty() {
        notice.push(format!("Credit: {}", m.credit));
    }
    let pack = Pack {
        description: o.get("description").cloned().unwrap_or_else(|| {
            let range = data::tier_range(&set_manifest).map_or(String::new(), |(lo, hi)| {
                format!(
                    ", with pattern tiers for images whose diagonal is {}",
                    diagonals(lo, hi)
                )
            });
            format!("{title}, {} stars{range}", m.stars)
        }),
        default: o.contains_key("default"),
        notice,
        catalog: CatalogFile {
            file: format!("{name}.fcat"),
            bytes: size(cat_path).unwrap_or(0),
            fingerprint: m.fingerprint.clone(),
            release: id.release.clone(),
            file_hash: file_hash(cat_path)?,
        },
        tiers: TierFolder {
            folder: format!("{name}-tiers"),
            set: set_manifest.clone(),
            file_hashes,
        },
        name,
    };
    check_pack(&pack)?;
    std::fs::create_dir_all(&out_dir).map_err(io_err(&out_dir))?;
    let index_path = out_dir.join(DATA_INDEX);
    let mut index = if index_path.is_file() {
        read_index(&index_path)?
    } else {
        DataIndex {
            version: INDEX_VERSION,
            packs: Vec::new(),
            tile_packs: Vec::new(),
        }
    };
    if index.tile_packs.iter().any(|p| p.name == pack.name) {
        return Err(format!(
            "{} already holds a pack in tiles named {}: give another --name",
            out_dir.display(),
            pack.name
        ));
    }
    if pack.default {
        for p in &mut index.packs {
            p.default = false;
        }
    }
    index.packs.retain(|p| p.name != pack.name);
    place(cat_path, &out_dir.join(&pack.catalog.file))?;
    let mut total = pack.catalog.bytes;
    for t in &set_manifest.tiers {
        place(
            &set_dir.join(&t.file),
            &out_dir.join(tier_asset(&pack.tiers.folder, &t.file)),
        )?;
        total += t.bytes;
    }
    eprintln!(
        "{}: {} in {} files in {}",
        pack.name,
        mb(total),
        set_manifest.tiers.len() + 1,
        out_dir.display()
    );
    index.packs.push(pack);
    let text = serde_json::to_string_pretty(&index).expect("json");
    std::fs::write(&index_path, text + "\n").map_err(io_err(&index_path))?;
    crate::out(&format!(
        "Wrote {}. Publish every file in {} as the assets of one release.",
        index_path.display(),
        out_dir.display()
    ))
}

fn read_or_new_index(out_dir: &Path) -> Result<DataIndex, String> {
    let index_path = out_dir.join(DATA_INDEX);
    if index_path.is_file() {
        read_index(&index_path)
    } else {
        Ok(DataIndex {
            version: INDEX_VERSION,
            packs: Vec::new(),
            tile_packs: Vec::new(),
        })
    }
}

fn pack_tiles(
    o: &std::collections::HashMap<String, String>,
    dir: &Path,
    out_dir: &Path,
) -> Result<(), String> {
    let cat = TileCatalog::open(dir).map_err(|e| e.to_string())?;
    let mut set = cat.manifest().clone();
    let name = o.get("name").cloned().unwrap_or_else(|| {
        dir.file_name()
            .map_or("tiles".into(), |s| s.to_string_lossy().into_owned())
    });
    let mut file_hashes = BTreeMap::new();
    for t in &set.tiles {
        eprintln!("checking {}", t.file);
        let path = dir.join(&t.file);
        let tile = FcatCatalog::open(&path).map_err(|e| e.to_string())?;
        tile.verify().map_err(|e| e.to_string())?;
        drop(tile);
        let hash = file_hash(&path)?;
        check_tile(&path, cat.manifest(), t, &hash, false)?;
        file_hashes.insert(t.file.clone(), hash);
    }
    set.pack = name.clone();
    let title = title(&set.name, &set.release);
    let mut notice = Vec::new();
    if !set.license.is_empty() {
        notice.push(format!("{title} data are licensed {}.", set.license));
    }
    if !set.credit.is_empty() {
        notice.push(format!("Credit: {}", set.credit));
    }
    let stars: u64 = set.tiles.iter().map(|t| t.stars).sum();
    let pack = TilePack {
        description: o.get("description").cloned().unwrap_or_else(|| {
            let depth = set
                .mag_limit
                .map_or(String::new(), |l| format!(" to magnitude {l}"));
            format!(
                "{title}, {stars} stars{depth}, in {} bands of {}° of declination",
                set.tiles.len(),
                set.band_deg
            )
        }),
        notice,
        folder: name.clone(),
        set,
        file_hashes,
        name,
    };
    check_tile_pack(&pack)?;
    std::fs::create_dir_all(out_dir).map_err(io_err(out_dir))?;
    let mut index = read_or_new_index(out_dir)?;
    if index.packs.iter().any(|p| p.name == pack.name) {
        return Err(format!(
            "{} already holds a pack named {}: give another --name",
            out_dir.display(),
            pack.name
        ));
    }
    index.tile_packs.retain(|p| p.name != pack.name);
    let mut total = 0;
    for t in &pack.set.tiles {
        place(
            &dir.join(&t.file),
            &out_dir.join(tier_asset(&pack.folder, &t.file)),
        )?;
        total += t.bytes;
    }
    eprintln!(
        "{}: {} in {} files in {}",
        pack.name,
        mb(total),
        pack.set.tiles.len(),
        out_dir.display()
    );
    index.tile_packs.push(pack);
    let index_path = out_dir.join(DATA_INDEX);
    let text = serde_json::to_string_pretty(&index).expect("json");
    std::fs::write(&index_path, text + "\n").map_err(io_err(&index_path))?;
    crate::out(&format!(
        "Wrote {}. Publish every file in {} as the assets of one release.",
        index_path.display(),
        out_dir.display()
    ))
}

pub(crate) fn run(args: &[&str]) -> Result<(), String> {
    match args {
        ["download", rest @ ..] => download(rest),
        ["pack", rest @ ..] => pack(rest),
        ["status", rest @ ..] => status(rest),
        rest => status(rest),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tile_pack(name: &str) -> TilePack {
        TilePack {
            name: name.into(),
            description: "Sky to 17".into(),
            notice: vec!["Test licence".into()],
            folder: name.into(),
            set: TileManifest {
                version: tiles::VERSION,
                name: "Sky".into(),
                release: "R1".into(),
                source_fingerprint: String::new(),
                epoch: 2016.0,
                mag_limit: Some(17.0),
                band_deg: 5.0,
                max_pm_mas_yr: 100.0,
                pack: name.into(),
                credit: String::new(),
                license: String::new(),
                tiles: vec![tiles::Tile {
                    band: 18,
                    file: "band-18.fcat".into(),
                    stars: 1,
                    bytes: 10,
                    fingerprint: "00ff".into(),
                }],
                empty: Vec::new(),
            },
            file_hashes: [("band-18.fcat".to_string(), "0123".to_string())].into(),
        }
    }

    fn read(tile_packs: Vec<TilePack>) -> Result<DataIndex, String> {
        let dir = std::env::temp_dir().join(format!("fayde-data-index-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join(format!("{}.json", tile_packs.len()));
        let index = DataIndex {
            version: INDEX_VERSION,
            packs: Vec::new(),
            tile_packs,
        };
        std::fs::write(&path, serde_json::to_string(&index).unwrap()).unwrap();
        let out = read_index(&path);
        let _ = std::fs::remove_file(&path);
        out
    }

    #[test]
    fn a_data_index_is_checked_in_full_before_any_of_it_is_shown() {
        assert!(read(vec![tile_pack("deep")]).is_ok());
        let e = read(vec![tile_pack("deep"), tile_pack("deep")]).unwrap_err();
        assert!(e.contains("two packs"), "{e}");
        let mut bad = tile_pack("deep");
        bad.set.tiles[0].file = "band\u{1b}[2J.fcat".into();
        let e = read(vec![bad]).unwrap_err();
        assert!(!e.chars().any(char::is_control), "{e:?}");
        let mut bad = tile_pack("deep");
        bad.set.band_deg = 1e-12;
        assert!(read(vec![bad]).is_err());
        let mut bad = tile_pack("deep");
        bad.set.max_pm_mas_yr = -1.0;
        assert!(read(vec![bad]).is_err());
        let mut bad = tile_pack("deep");
        bad.file_hashes
            .insert("band-18.fcat".into(), "01\u{1b}[2J".into());
        assert!(read(vec![bad]).is_err());
        let mut other = tile_pack("deep-2");
        other.folder = "Deep".into();
        let e = read(vec![tile_pack("deep"), other]).unwrap_err();
        assert!(e.contains("two packs name the file or folder"), "{e}");
    }

    #[test]
    fn a_catalog_entry_without_a_release_pairs_by_its_fingerprint() {
        let entry: CatalogFile = serde_json::from_str(
            r#"{"file":"a.fcat","bytes":1,"fingerprint":"00ff","file_hash":"0123"}"#,
        )
        .unwrap();
        assert_eq!(entry.identity(), "00ff");
    }
}
