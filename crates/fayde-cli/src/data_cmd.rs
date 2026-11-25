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
use fayde_catalog::{fcat::FcatCatalog, Catalog};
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
fayde data download [<pack>] [--fov <lo>:<hi>] [--dir <folder>] [--mirror <url>] [--verify]
fayde data pack --catalog <file.fcat> --index <set folder> -o <folder> [--name <name>]
                [--description <text>] [--default]

The data folder holds the catalogue and pattern tier sets that fayde solve uses when it is
given no --catalog or --index: FAYDE_DATA when set, else ~/Library/Application Support/fayde
(macOS), %LOCALAPPDATA%\\fayde (Windows), or $XDG_DATA_HOME/fayde or ~/.local/share/fayde
(Linux and others). fayde data shows what it holds, and --dir names another folder.

download  Fetches a pack, a catalogue and its tier set, from Fayde's data release or --mirror,
          into the data folder or --dir. It prints the catalogue's licence and credit before it
          downloads any file, and saves them beside the files. Each file is checked against the
          release's lengths and hashes. Run it again to resume; files already here are kept,
          and --verify reads them again in full first. --fov downloads only the tiers from lo
          to hi degrees; tiers already here stay. Without a pack name it fetches the release's
          default pack. Needs curl.
pack      Checks a catalogue file and a tier set built from it, then writes a data index
          (fayde-data.json) and the files that a data release serves. A name holds letters,
          digits, '.', '_' and '-'. --default marks the pack that download fetches when given
          no name.

Data packs and their licences: docs/data.md.";

/// What a data release serves: its packs.
#[derive(Debug, Clone, Serialize, Deserialize)]
struct DataIndex {
    version: u32,
    packs: Vec<Pack>,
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
    /// The 64-bit FNV-1a hash of every byte of the file ([`file_hash`]).
    file_hash: String,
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

/// Whether `name` is a portable file name: ASCII letters, digits, `.`, `_` and `-`, not
/// starting with a dot. Names in a downloaded index must pass, so that no file lands outside the
/// data folder and every name goes into a URL unchanged.
fn plain(name: &str) -> bool {
    !name.is_empty()
        && !name.starts_with('.')
        && name
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-'))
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
            "the pack names '{bad}': a name holds only letters, digits, '.', '_' and '-'"
        ));
    }
    let set = &pack.tiers.set;
    let fail = |w: String| Err(format!("pack {}: {w}", pack.name));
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
    if set.catalog_release != pack.catalog.fingerprint {
        return fail(format!(
            "its tier set was built from catalogue {}, not from {} ({})",
            set.catalog_release, pack.catalog.file, pack.catalog.fingerprint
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

/// The catalog at `path` as the index lists it: right length and stated fingerprint. With
/// `full`, every byte is read and its hash checked.
fn check_catalog(path: &Path, want: &CatalogFile, full: bool) -> Result<(), String> {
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

/// The tier at `path` as the index lists it: right length and stated content hash. With `full`,
/// every byte is read and its hash checked against `file_hash`.
fn check_tier(path: &Path, want: &TierEntry, file_hash: &str, full: bool) -> Result<(), String> {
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
    let index: DataIndex = serde_json::from_str(&text)
        .map_err(|e| format!("{}: not a Fayde data index ({e})", path.display()))?;
    if index.version != INDEX_VERSION {
        return Err(format!(
            "{}: data index version {}, this Fayde reads version {INDEX_VERSION}; update Fayde",
            path.display(),
            index.version
        ));
    }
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

fn download(args: &[&str]) -> Result<(), String> {
    let (name, rest) = match args.split_first() {
        Some((first, rest)) if !first.starts_with('-') => (Some(*first), rest),
        _ => (None, args),
    };
    let o = crate::options(rest, &["fov", "dir", "mirror"], &["verify"])?;
    let full_check = o.contains_key("verify");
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
    let pack = match name {
        Some(n) => index.packs.iter().find(|p| p.name == n).ok_or_else(|| {
            format!(
                "{mirror} has no pack '{n}'; it has: {}",
                index
                    .packs
                    .iter()
                    .map(|p| p.name.as_str())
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
    let need_catalog = check_catalog(&cat_path, &pack.catalog, full_check).is_err();
    let need_tiers: Vec<&TierEntry> = wanted
        .iter()
        .copied()
        .filter(|t| check_tier(&tier_dir.join(&t.file), t, &hash_of(t), full_check).is_err())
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
            check_catalog(p, &pack.catalog, true)?;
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
                check_tier(p, t, &hash_of(t), true)?;
                std::fs::rename(p, &target).map_err(io_err(&target))
            },
        )?;
    }

    let mut manifest = pack.tiers.set.clone();
    manifest
        .tiers
        .retain(|t| check_tier(&tier_dir.join(&t.file), t, &hash_of(t), false).is_ok());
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
    let same = |a: &Path, b: &Path| match (std::fs::canonicalize(a), std::fs::canonicalize(b)) {
        (Ok(a), Ok(b)) => a == b,
        _ => false,
    };
    let looked_in = data::data_dir().is_some_and(|d| same(&d.path, &dir));
    if from == "--dir" && !looked_in {
        let at = std::path::absolute(&dir).unwrap_or(dir.clone());
        let set = if cfg!(windows) {
            format!("$env:FAYDE_DATA = \"{}\"", at.display())
        } else {
            format!("export FAYDE_DATA=\"{}\"", at.display())
        };
        eprintln!(
            "Solves look in another data folder. To use this one, set FAYDE_DATA:\n    {set}"
        );
    }
    status_text(&dir, from).map(|s| crate::out(&s))?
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
        let id = cat.id();
        for set_path in data::tier_sets_for(dir, &id) {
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
    let set_dir = Path::new(o.get("index").ok_or(usage)?);
    let out_dir = PathBuf::from(o.get("o").or_else(|| o.get("output")).ok_or(usage)?);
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
        }
    };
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

pub(crate) fn run(args: &[&str]) -> Result<(), String> {
    match args {
        ["download", rest @ ..] => download(rest),
        ["pack", rest @ ..] => pack(rest),
        ["status", rest @ ..] => status(rest),
        rest => status(rest),
    }
}
