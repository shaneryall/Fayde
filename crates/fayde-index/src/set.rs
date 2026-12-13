//! A tier set: pattern indexes for a range of fields of view, one file per tier, in a folder with
//! a manifest (`index-set.json`).
//!
//! Tier fields are powers of √2 times 1°, so sets built for different ranges share their tiers.
//! A tier serves frames whose diagonal is about 1 to 2 times its field, so every diagonal in the
//! range has a tier near the middle of its band. Index series in √2 field steps follow
//! astrometry.net (Lang et al. 2010, *AJ* 139, 1782); one file per tier with a manifest is a
//! Fayde choice, so that a user can fetch or rebuild only the tiers their fields need.

use std::{
    fmt, io,
    path::{Path, PathBuf},
};

use fayde_core::Portable;
use serde::{Deserialize, Serialize};

use crate::Index;

/// The manifest's file name in a tier set's folder.
pub const MANIFEST: &str = "index-set.json";
/// The manifest layout that [`SetManifest::read`] reads.
pub const MANIFEST_VERSION: u32 = 1;

/// What a tier set holds: the catalog its tiers were built from, and each tier file.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SetManifest {
    pub version: u32,
    pub catalog_name: String,
    pub catalog_release: String,
    /// Tiers in increasing field of view.
    pub tiers: Vec<TierEntry>,
}

/// One tier file of a set.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TierEntry {
    /// File name inside the set's folder.
    pub file: String,
    pub fov_deg: f64,
    /// File length in bytes.
    pub bytes: u64,
    /// The index's content hash, as `fayde index info` prints it (16 hex digits).
    pub content_hash: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub catalog_fingerprint: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub catalog_epoch: Option<f64>,
}

#[derive(Debug)]
pub enum SetError {
    Io(PathBuf, io::Error),
    /// The manifest is missing, unreadable, or from another layout.
    Manifest(PathBuf, String),
    /// A tier file is missing or differs from the manifest.
    Tier(PathBuf, String),
}

impl fmt::Display for SetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(p, e) => write!(f, "{}: {e}", p.display()),
            Self::Manifest(p, e) | Self::Tier(p, e) => write!(f, "{}: {e}", p.display()),
        }
    }
}

impl std::error::Error for SetError {}

/// Tier fields of view from `lo_deg` to `hi_deg`: each 2^(k/2) degrees in the range, with a
/// margin of 0.5% for ranges written to three decimals (`0.354` for √2 / 4).
pub fn tier_fovs(lo_deg: f64, hi_deg: f64) -> Vec<f64> {
    if !(lo_deg > 0.0 && hi_deg >= lo_deg && hi_deg.is_finite()) {
        return Vec::new();
    }
    let k = |deg: f64| 2.0 * deg.pln() / std::f64::consts::LN_2;
    let first = (k(lo_deg * 0.995)).ceil() as i32;
    let last = (k(hi_deg * 1.005)).floor() as i32;
    (first..=last).map(|k| 2f64.ppowf(k as f64 / 2.0)).collect()
}

/// The file name of the tier for `fov_deg`, with the field to three decimals.
pub fn tier_file_name(fov_deg: f64) -> String {
    format!("tier-{fov_deg:.3}.fidx")
}

/// Formats a content hash as `fayde index info` prints it.
pub fn hash_hex(hash: u64) -> String {
    format!("{hash:016x}")
}

/// Returns `true` if `path` is a folder with a tier-set manifest.
pub fn is_set(path: &Path) -> bool {
    path.is_dir() && path.join(MANIFEST).is_file()
}

impl SetManifest {
    /// An empty set for the catalog `name` and `release`.
    pub fn new(catalog_name: &str, catalog_release: &str) -> Self {
        Self {
            version: MANIFEST_VERSION,
            catalog_name: catalog_name.into(),
            catalog_release: catalog_release.into(),
            tiers: Vec::new(),
        }
    }

    pub fn read(dir: &Path) -> Result<Self, SetError> {
        let path = dir.join(MANIFEST);
        let text = std::fs::read_to_string(&path).map_err(|e| SetError::Io(path.clone(), e))?;
        let m: Self = serde_json::from_str(&text)
            .map_err(|e| SetError::Manifest(path.clone(), format!("unreadable manifest: {e}")))?;
        if m.version != MANIFEST_VERSION {
            return Err(SetError::Manifest(
                path,
                format!(
                    "manifest version {}, this Fayde reads version {MANIFEST_VERSION}",
                    m.version
                ),
            ));
        }
        for t in &m.tiers {
            if t.file.is_empty() || Path::new(&t.file).components().count() != 1 {
                return Err(SetError::Manifest(
                    path,
                    format!("tier file '{}' is not a file name in the folder", t.file),
                ));
            }
        }
        Ok(m)
    }

    /// Writes the manifest to a temporary file in `dir` and renames it into place.
    pub fn write(&self, dir: &Path) -> Result<(), SetError> {
        let path = dir.join(MANIFEST);
        let tmp = dir.join(format!(".{MANIFEST}.tmp-{}", std::process::id()));
        let text = serde_json::to_string_pretty(self)
            .map_err(|e| SetError::Manifest(path.clone(), e.to_string()))?;
        std::fs::write(&tmp, text + "\n").map_err(|e| SetError::Io(tmp.clone(), e))?;
        std::fs::rename(&tmp, &path).map_err(|e| SetError::Io(path, e))
    }

    /// Adds or replaces the tier for `index`, stored as `file`, and keeps the tiers in order.
    pub fn put(&mut self, file: &str, index: &Index, bytes: u64) {
        self.put_from(file, index, bytes, None);
    }

    pub fn put_from(
        &mut self,
        file: &str,
        index: &Index,
        bytes: u64,
        source: Option<&dyn fayde_catalog::Catalog>,
    ) {
        self.tiers.retain(|t| t.file != file);
        self.tiers.push(TierEntry {
            file: file.into(),
            fov_deg: index.meta().params.fov_deg,
            bytes,
            content_hash: hash_hex(index.content_hash()),
            catalog_fingerprint: source.and_then(|c| c.fingerprint()).map(str::to_owned),
            catalog_epoch: source.and_then(|c| c.reference_epoch()),
        });
        self.tiers
            .sort_by(|a, b| a.fov_deg.total_cmp(&b.fov_deg).then(a.file.cmp(&b.file)));
    }

    /// Opens every tier in `dir` and checks each with [`SetManifest::open_tier`].
    pub fn open(&self, dir: &Path) -> Result<Vec<(PathBuf, Index)>, SetError> {
        self.tiers
            .iter()
            .map(|t| {
                let path = dir.join(&t.file);
                self.open_tier(dir, t).map(|index| (path, index))
            })
            .collect()
    }

    /// Opens one tier and checks it against the manifest: its length, the content hash the file
    /// states, and its catalog. [`Index::verify`] checks the contents.
    pub fn open_tier(&self, dir: &Path, tier: &TierEntry) -> Result<Index, SetError> {
        let path = dir.join(&tier.file);
        let len = std::fs::metadata(&path)
            .map_err(|e| SetError::Io(path.clone(), e))?
            .len();
        if len != tier.bytes {
            return Err(SetError::Tier(
                path,
                format!(
                    "{len} bytes, the manifest lists {}: the file is incomplete or was replaced; \
                     build or download the tier again",
                    tier.bytes
                ),
            ));
        }
        let index = Index::open(&path).map_err(|e| SetError::Tier(path.clone(), e.to_string()))?;
        let hash = hash_hex(index.content_hash());
        let meta = index.meta();
        tier.check_fov(&index)
            .map_err(|e| SetError::Tier(path.clone(), e))?;
        if hash != tier.content_hash
            || meta.catalog_name != self.catalog_name
            || meta.catalog_release != self.catalog_release
        {
            return Err(SetError::Tier(
                path,
                format!(
                    "content hash {hash} from catalog {} {}, the manifest lists {} from {} {}",
                    meta.catalog_name,
                    meta.catalog_release,
                    tier.content_hash,
                    self.catalog_name,
                    self.catalog_release
                ),
            ));
        }
        Ok(index)
    }
}

impl TierEntry {
    pub fn check_fov(&self, index: &Index) -> Result<(), String> {
        let actual = index.meta().params.fov_deg;
        if self.fov_deg != actual {
            return Err(format!(
                "field of view {actual}°, the manifest lists {}°",
                self.fov_deg
            ));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tier_fields_are_powers_of_root_two_inside_the_range() {
        let f = tier_fovs(0.25, 2.0);
        let names: Vec<String> = f.iter().map(|&x| tier_file_name(x)).collect();
        assert_eq!(
            names,
            [
                "tier-0.250.fidx",
                "tier-0.354.fidx",
                "tier-0.500.fidx",
                "tier-0.707.fidx",
                "tier-1.000.fidx",
                "tier-1.414.fidx",
                "tier-2.000.fidx"
            ]
        );
        assert_eq!(tier_fovs(0.354, 0.707).len(), 3);
        assert_eq!(tier_fovs(0.8, 0.9), Vec::<f64>::new());
        assert!(tier_fovs(f64::NAN, 1.0).is_empty());
        assert!(tier_fovs(2.0, 1.0).is_empty());
    }

    #[test]
    fn manifests_refuse_paths_outside_the_folder_and_other_versions() {
        let dir = std::env::temp_dir().join(format!("fayde-set-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut m = SetManifest::new("UCAC4", "2012");
        m.tiers.push(TierEntry {
            file: "../tier-1.000.fidx".into(),
            fov_deg: 1.0,
            bytes: 1,
            content_hash: "0".repeat(16),
            catalog_fingerprint: None,
            catalog_epoch: None,
        });
        m.write(&dir).unwrap();
        assert!(matches!(
            SetManifest::read(&dir),
            Err(SetError::Manifest(..))
        ));
        m.tiers.clear();
        m.version = 9;
        m.write(&dir).unwrap();
        assert!(matches!(
            SetManifest::read(&dir),
            Err(SetError::Manifest(..))
        ));
        m.version = MANIFEST_VERSION;
        m.write(&dir).unwrap();
        assert_eq!(SetManifest::read(&dir).unwrap(), m);
        assert!(is_set(&dir));
    }
}
