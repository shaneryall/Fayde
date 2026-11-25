//! Fayde's data folder: where `fayde data download` puts a catalog and its pattern tier sets, and
//! where a solve looks when it isn't given a catalog or indexes.
//!
//! The folder is `FAYDE_DATA` when that is set, and otherwise the platform's folder for a user's
//! application data: `~/Library/Application Support/fayde` on macOS, `%LOCALAPPDATA%\fayde` on
//! Windows, and `$XDG_DATA_HOME/fayde` or `~/.local/share/fayde` elsewhere (the XDG Base
//! Directory Specification). It holds `.fcat` catalog files and tier-set folders side by side;
//! a tier set serves a catalog when its manifest names that catalog and its data release (for
//! a file imported without a release, its fingerprint).
//! `installed.json` names what `fayde data download` installed last, which a solve uses when the
//! folder holds more than one catalog.

use std::path::{Path, PathBuf};

use fayde_catalog::CatalogId;
use fayde_index::set::{self, SetManifest};
use serde::{Deserialize, Serialize};

/// The environment variable that names the data folder.
pub const DATA_ENV: &str = "FAYDE_DATA";
/// The file in the data folder that names the installed pack.
pub const INSTALLED: &str = "installed.json";

/// What `fayde data download` installed: the pack, and the files and folder it put in the data
/// folder.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Installed {
    pub pack: String,
    /// The catalog file, in the data folder.
    pub catalog: String,
    /// The tier-set folder, in the data folder.
    pub tiers: String,
    /// Where the files came from.
    pub source: String,
}

/// The installed pack recorded in `dir`, if any.
pub fn installed(dir: &Path) -> Option<Installed> {
    let text = std::fs::read_to_string(dir.join(INSTALLED)).ok()?;
    serde_json::from_str(&text).ok()
}

/// Records `what` as the installed pack in `dir`, through a temporary file renamed into place.
pub fn write_installed(dir: &Path, what: &Installed) -> std::io::Result<()> {
    let path = dir.join(INSTALLED);
    let tmp = dir.join(format!(".{INSTALLED}.tmp-{}", std::process::id()));
    let text = serde_json::to_string_pretty(what).map_err(std::io::Error::other)?;
    std::fs::write(&tmp, text + "\n")?;
    std::fs::rename(&tmp, &path)
}

/// Where the data folder is, and why.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DataDir {
    pub path: PathBuf,
    /// True when `FAYDE_DATA` named it.
    pub from_env: bool,
}

fn env_path(name: &str) -> Option<PathBuf> {
    std::env::var_os(name)
        .filter(|v| !v.is_empty())
        .map(PathBuf::from)
}

/// The platform's folder for a user's application data, before `fayde` is added to it.
fn platform_base() -> Option<PathBuf> {
    if cfg!(target_os = "macos") {
        env_path("HOME").map(|h| h.join("Library").join("Application Support"))
    } else if cfg!(windows) {
        env_path("LOCALAPPDATA")
    } else {
        env_path("XDG_DATA_HOME")
            .filter(|p| p.is_absolute())
            .or_else(|| env_path("HOME").map(|h| h.join(".local").join("share")))
    }
}

/// The data folder: `FAYDE_DATA`, else the platform default. `None` when neither is known, as
/// with no home folder.
pub fn data_dir() -> Option<DataDir> {
    if let Some(path) = env_path(DATA_ENV) {
        return Some(DataDir {
            path,
            from_env: true,
        });
    }
    platform_base().map(|b| DataDir {
        path: b.join("fayde"),
        from_env: false,
    })
}

/// The catalogs directly in `dir`, by name: `.fcat` files and folders of tiles.
pub fn catalogs(dir: &Path) -> Vec<PathBuf> {
    let mut out: Vec<PathBuf> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.path())
        .filter(|p| {
            (p.is_file() && p.extension().is_some_and(|x| x == "fcat"))
                || fayde_catalog::tiles::is_tile_set(p)
        })
        .collect();
    out.sort();
    out
}

/// The catalog a solve uses from `dir`: the installed pack's catalog, else the folder's only
/// catalog. `Ok(None)` when it holds none, and an error naming them when it holds several
/// and no pack names one, since a solve can't choose among them.
pub fn default_catalog(dir: &Path) -> Result<Option<PathBuf>, String> {
    if let Some(i) = installed(dir) {
        let p = dir.join(&i.catalog);
        if p.is_file() || fayde_catalog::tiles::is_tile_set(&p) {
            return Ok(Some(p));
        }
    }
    let found = catalogs(dir);
    match found.as_slice() {
        [] => Ok(None),
        [one] => Ok(Some(one.clone())),
        many => Err(format!(
            "the data folder {} holds {} catalogs ({}): give the one to use with --catalog",
            dir.display(),
            many.len(),
            many.iter()
                .filter_map(|p| p.file_name())
                .map(|n| n.to_string_lossy())
                .collect::<Vec<_>>()
                .join(", ")
        )),
    }
}

/// The catalogs in `dir` other than `main` that share its name and release and were cut at a
/// fainter magnitude, deepest first: the deep tiles that serve narrow frames beside the default
/// catalog. A main catalog that records no magnitude limit may hold every star of the release,
/// so none is deeper.
pub fn deeper_catalogs(
    dir: &Path,
    main: &Path,
    id: &CatalogId,
    limit: Option<f32>,
) -> Vec<PathBuf> {
    let Some(limit) = limit else {
        return Vec::new();
    };
    let same = |p: &Path| match (std::fs::canonicalize(p), std::fs::canonicalize(main)) {
        (Ok(a), Ok(b)) => a == b,
        _ => false,
    };
    let mut found: Vec<(f32, PathBuf)> = catalogs(dir)
        .into_iter()
        .filter(|p| !same(p))
        .filter_map(|p| {
            let c = fayde_catalog::open(&p).ok()?;
            let other = c.id();
            let deeper = c.mag_limit()? > limit;
            (other.name.eq_ignore_ascii_case(&id.name) && other.release == id.release && deeper)
                .then(|| (c.mag_limit().unwrap_or(0.0), p))
        })
        .collect();
    found.sort_by(|a, b| b.0.total_cmp(&a.0));
    found.into_iter().map(|(_, p)| p).collect()
}

/// The tier sets directly in `dir`, with their manifests, by folder name.
pub fn tier_sets(dir: &Path) -> Vec<(PathBuf, SetManifest)> {
    let mut out: Vec<(PathBuf, SetManifest)> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.path())
        .filter(|p| set::is_set(p))
        .filter_map(|p| SetManifest::read(&p).ok().map(|m| (p, m)))
        .collect();
    out.sort_by(|a, b| a.0.cmp(&b.0));
    out
}

/// The tier sets in `dir` built from `catalog`: the same name and data release, so that sets
/// built from one release serve its files of any depth and its tiles. An `.fcat` file imported
/// without a release gives its fingerprint as its release, so it pairs only with sets built from
/// itself. A set or catalog that states no release matches nothing, so a solve never picks
/// indexes for a catalog it can't tell apart; `--index` still takes them.
pub fn tier_sets_for(dir: &Path, catalog: &CatalogId) -> Vec<PathBuf> {
    tier_sets(dir)
        .into_iter()
        .filter(|(_, m)| {
            m.catalog_name.eq_ignore_ascii_case(&catalog.name)
                && !catalog.release.is_empty()
                && m.catalog_release == catalog.release
        })
        .map(|(p, _)| p)
        .collect()
}

/// The fields of view a tier set covers, in degrees: its narrowest and widest tier.
pub fn tier_range(manifest: &SetManifest) -> Option<(f64, f64)> {
    let first = manifest.tiers.first()?.fov_deg;
    let last = manifest.tiers.last()?.fov_deg;
    Some((first, last))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn scratch(tag: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("fayde-data-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn set_in(dir: &Path, folder: &str, name: &str, release: &str) {
        let p = dir.join(folder);
        std::fs::create_dir_all(&p).unwrap();
        SetManifest::new(name, release).write(&p).unwrap();
    }

    #[test]
    fn one_catalog_is_the_default_and_several_need_a_choice() {
        let d = scratch("catalogs");
        assert_eq!(default_catalog(&d).unwrap(), None);
        std::fs::write(d.join("b.fcat"), b"x").unwrap();
        std::fs::write(d.join("notes.txt"), b"x").unwrap();
        assert_eq!(default_catalog(&d).unwrap(), Some(d.join("b.fcat")));
        std::fs::write(d.join("a.fcat"), b"x").unwrap();
        let e = default_catalog(&d).unwrap_err();
        assert!(
            e.contains("a.fcat, b.fcat") && e.contains("--catalog"),
            "{e}"
        );
        let pack = Installed {
            pack: "p".into(),
            catalog: "b.fcat".into(),
            tiers: "b-tiers".into(),
            source: "https://example.org/data".into(),
        };
        write_installed(&d, &pack).unwrap();
        assert_eq!(installed(&d).as_ref(), Some(&pack));
        assert_eq!(default_catalog(&d).unwrap(), Some(d.join("b.fcat")));
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn tier_sets_serve_only_the_catalog_they_were_built_from() {
        let d = scratch("sets");
        set_in(&d, "gaia-tiers", "Gaia DR3", "193a721782f4a40e");
        set_in(&d, "other-gaia-tiers", "Gaia DR3", "0000000000000000");
        set_in(&d, "ucac4-tiers", "UCAC4", "2012");
        set_in(&d, "unnamed-tiers", "Tycho-2", "");
        std::fs::create_dir_all(d.join("empty")).unwrap();
        let id = |name: &str, release: &str| CatalogId {
            name: name.into(),
            release: release.into(),
            location: String::new(),
        };
        assert_eq!(
            tier_sets_for(&d, &id("Gaia DR3", "193a721782f4a40e")),
            [d.join("gaia-tiers")]
        );
        assert_eq!(
            tier_sets_for(&d, &id("ucac4", "2012")),
            [d.join("ucac4-tiers")]
        );
        assert!(tier_sets_for(&d, &id("Tycho-2", "")).is_empty());
        assert!(tier_sets_for(&d, &id("Tycho-2", "2000")).is_empty());
        assert_eq!(tier_sets(&d).len(), 4);
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn a_deeper_catalog_needs_the_same_release_and_a_recorded_limit() {
        use fayde_catalog::fcat::{write, Record, WriteMeta};
        let d = scratch("deeper");
        let star = Record {
            id: 1,
            ra_deg: 10.0,
            dec_deg: 5.0,
            pm_mas_yr: [0.0, 0.0],
            mag: 9.0,
            pos_err_mas: [1.0, 1.0],
            pm_err_mas_yr: 1.0,
        };
        let file = |name: &str, release: &str, limit: Option<f32>| {
            let meta = WriteMeta {
                name: "Sky".into(),
                release: release.into(),
                source: String::new(),
                columns: String::new(),
                band: fayde_catalog::Band::GaiaG,
                epoch: 2016.0,
                mag_limit: limit,
                store_ids: true,
                created_by: String::new(),
                credit: String::new(),
                license: String::new(),
            };
            write(d.join(name), vec![star], &meta).unwrap();
            d.join(name)
        };
        let main = file("main.fcat", "R1", Some(15.0));
        let deep = file("deep.fcat", "R1", Some(17.0));
        file("deeper-other.fcat", "R2", Some(19.0));
        file("shallow.fcat", "R1", Some(13.0));
        let id = CatalogId {
            name: "Sky".into(),
            release: "R1".into(),
            location: String::new(),
        };
        assert_eq!(deeper_catalogs(&d, &main, &id, Some(15.0)), [deep]);
        assert!(deeper_catalogs(&d, &main, &id, None).is_empty());
        let _ = std::fs::remove_dir_all(&d);
    }
}
