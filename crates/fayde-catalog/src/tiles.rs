//! A catalogue in tiles: one `.fcat` file per band of declination, in a folder with a manifest
//! (`catalog-set.json`).
//!
//! A deep catalogue, such as Gaia DR3 to G = 17 (3.8 GB), then ships as files of tens to
//! hundreds of megabytes, and a user can download only the bands that their fields need. A cone
//! reads the bands that it touches; a band that isn't in the folder makes a strict query fail
//! with the command that fetches it. Tiles are bands of declination because a band holds whole
//! zones of an `.fcat` file, so [`split`] reads each band as one run of records, and the bands
//! that a cone touches follow from its declinations alone. Fayde choice.

use std::{
    ops::RangeInclusive,
    path::{Path, PathBuf},
    sync::OnceLock,
};

use fayde_core::{Epoch, SkyPos};
use serde::{Deserialize, Serialize};

use crate::{
    brightest_first,
    dense::motion_pad,
    fcat::{self, FcatCatalog, WriteMeta, ZONES, ZONE_DEG},
    Catalog, CatalogError, CatalogId, Star, StarQuery,
};

/// The manifest's file name in a tile set's folder.
pub const MANIFEST: &str = "catalog-set.json";
/// The manifest layout that [`TileManifest::read`] reads.
pub const VERSION: u32 = 1;

/// What a tile set holds: the catalogue it was split from, and the bands in this folder.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TileManifest {
    pub version: u32,
    pub name: String,
    pub release: String,
    /// The fingerprint of the `.fcat` file that the tiles were split from, which stands for the
    /// release when the file has none, as [`FcatCatalog`]'s identity does.
    #[serde(default)]
    pub source_fingerprint: String,
    /// The epoch of the positions, as a Julian year.
    pub epoch: f64,
    pub mag_limit: Option<f32>,
    /// The height of each band in degrees; band `k` starts at declination −90° + k × `band_deg`.
    pub band_deg: f64,
    /// The fastest proper motion in the whole catalogue, in mas/yr, which pads every cone so that
    /// a star that has moved across a band edge is still found.
    pub max_pm_mas_yr: f64,
    /// The data pack that these tiles come from, which names the download command for missing
    /// bands; empty for a set made by hand.
    #[serde(default)]
    pub pack: String,
    pub credit: String,
    pub license: String,
    /// The bands in this folder, in increasing order.
    pub tiles: Vec<Tile>,
    /// The bands that hold no stars in the whole catalogue, in increasing order: a search there
    /// finds nothing rather than asking for a download.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub empty: Vec<u32>,
}

/// One band of a tile set.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Tile {
    pub band: u32,
    /// The `.fcat` file's name in the folder.
    pub file: String,
    pub stars: u64,
    pub bytes: u64,
    pub fingerprint: String,
}

/// The file name of band `band`.
pub fn tile_file(band: u32) -> String {
    format!("band-{band:02}.fcat")
}

/// Returns `true` if `path` is a folder with a tile-set manifest.
pub fn is_tile_set(path: &Path) -> bool {
    path.is_dir() && path.join(MANIFEST).is_file()
}

fn malformed(path: &Path, reason: impl Into<String>) -> CatalogError {
    CatalogError::Malformed {
        path: path.into(),
        reason: reason.into(),
    }
}

/// The number of 0.2° zones in a band of `band_deg` degrees, if that is a whole number from 1 to
/// the 900 zones of the sky.
fn zones_per_band(band_deg: f64) -> Option<usize> {
    let zones = band_deg / ZONE_DEG;
    let whole = zones.round();
    ((zones - whole).abs() < 1e-9 && (1.0..=ZONES as f64).contains(&whole))
        .then_some(whole as usize)
}

/// Whether `s` is empty or a name that is safe in a command line and a file name: at most 64
/// letters, digits, '.', '_' and '-', starting with a letter or digit.
pub fn portable_name(s: &str) -> bool {
    s.is_empty()
        || (s.len() <= 64
            && s.starts_with(|c: char| c.is_ascii_alphanumeric())
            && s.chars()
                .all(|c| c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-')))
}

impl TileManifest {
    /// The number of bands that cover the sky.
    pub fn bands(&self) -> u32 {
        ZONES.div_ceil(zones_per_band(self.band_deg).unwrap_or(ZONES)) as u32
    }

    /// The band that holds declination `dec_deg`.
    pub fn band_of(&self, dec_deg: f64) -> u32 {
        (((dec_deg + 90.0) / self.band_deg).floor().max(0.0) as u32).min(self.bands() - 1)
    }

    /// The declinations, in degrees, that band `band` covers.
    pub fn band_range(&self, band: u32) -> (f64, f64) {
        let lo = -90.0 + f64::from(band) * self.band_deg;
        (lo, (lo + self.band_deg).min(90.0))
    }

    pub fn read(dir: &Path) -> Result<Self, CatalogError> {
        let path = dir.join(MANIFEST);
        let text = std::fs::read_to_string(&path).map_err(|source| CatalogError::Io {
            path: path.clone(),
            source,
        })?;
        let m: Self = serde_json::from_str(&text)
            .map_err(|e| malformed(&path, format!("unreadable tile-set manifest: {e}")))?;
        if m.version != VERSION {
            return Err(malformed(
                &path,
                format!(
                    "tile-set manifest version {}, this Fayde reads version {VERSION}",
                    m.version
                ),
            ));
        }
        m.validate().map_err(|reason| malformed(&path, reason))?;
        Ok(m)
    }

    /// Checks what a reader relies on: the band height, the pack name, plain text, plain tile file
    /// names, bands in increasing order inside the sky, and finite epoch, limit and motion.
    pub fn validate(&self) -> Result<(), String> {
        if zones_per_band(self.band_deg).is_none() {
            return Err(format!(
                "band height {}° is not a multiple of 0.2° from 0.2° to 180°",
                self.band_deg
            ));
        }
        if !portable_name(&self.pack) {
            return Err(
                "the pack name is not 1 to 64 letters, digits, '.', '_' and '-' starting with a \
                 letter or digit"
                    .into(),
            );
        }
        let text = [
            &self.name,
            &self.release,
            &self.source_fingerprint,
            &self.credit,
            &self.license,
        ];
        if text.iter().any(|s| s.chars().any(char::is_control)) {
            return Err("the manifest's text holds control characters".into());
        }
        if !self.epoch.is_finite()
            || self.mag_limit.is_some_and(|l| !l.is_finite())
            || !(self.max_pm_mas_yr.is_finite() && self.max_pm_mas_yr >= 0.0)
        {
            return Err(
                "the manifest's epoch, magnitude limit or proper motion is not a \
                        finite value"
                    .into(),
            );
        }
        let bands = self.bands();
        for (k, t) in self.tiles.iter().enumerate() {
            let plain = !t.file.is_empty()
                && !t.file.starts_with('.')
                && !t.file.chars().any(char::is_control)
                && Path::new(&t.file).components().count() == 1
                && t.fingerprint.chars().all(|c| c.is_ascii_hexdigit());
            let ordered = k == 0 || self.tiles[k - 1].band < t.band;
            let unique = self.tiles[..k]
                .iter()
                .all(|u| !u.file.eq_ignore_ascii_case(&t.file));
            if !plain || t.band >= bands || !ordered || !unique {
                return Err(format!(
                    "tile {:?} of band {} is not a valid entry",
                    t.file, t.band
                ));
            }
        }
        for (k, b) in self.empty.iter().enumerate() {
            let ordered = k == 0 || self.empty[k - 1] < *b;
            let listed = self.tiles.iter().any(|t| t.band == *b);
            if *b >= bands || !ordered || listed {
                return Err(format!("empty band {b} is not a valid entry"));
            }
        }
        Ok(())
    }

    /// Whether band `band` is in this folder or known to hold no stars.
    pub fn holds(&self, band: u32) -> bool {
        self.empty.binary_search(&band).is_ok()
            || self.tiles.binary_search_by_key(&band, |t| t.band).is_ok()
    }

    /// Writes the manifest to a temporary file in `dir` and renames it into place.
    pub fn write(&self, dir: &Path) -> std::io::Result<()> {
        let text = serde_json::to_string_pretty(self).map_err(std::io::Error::other)?;
        fayde_core::fsutil::write_atomic(&dir.join(MANIFEST), (text + "\n").as_bytes())
    }
}

/// A tile set opened for cone searches. Each band's file opens on first use.
pub struct TileCatalog {
    dir: PathBuf,
    manifest: TileManifest,
    opened: Vec<OnceLock<Result<FcatCatalog, String>>>,
}

impl TileCatalog {
    pub fn open(dir: impl AsRef<Path>) -> Result<Self, CatalogError> {
        let dir = dir.as_ref().to_path_buf();
        let manifest = TileManifest::read(&dir)?;
        for t in &manifest.tiles {
            let path = dir.join(&t.file);
            let len = std::fs::metadata(&path)
                .map_err(|source| CatalogError::Io {
                    path: path.clone(),
                    source,
                })?
                .len();
            if len != t.bytes {
                return Err(malformed(
                    &path,
                    format!(
                        "{len} bytes, the tile-set manifest lists {}: the file is incomplete or \
                         was replaced; download it again",
                        t.bytes
                    ),
                ));
            }
        }
        let opened = manifest.tiles.iter().map(|_| OnceLock::new()).collect();
        Ok(Self {
            dir,
            manifest,
            opened,
        })
    }

    pub fn manifest(&self) -> &TileManifest {
        &self.manifest
    }

    /// Opens every tile's header and checks it against the manifest, as the first search in
    /// each band would.
    pub fn check(&self) -> Result<(), CatalogError> {
        (0..self.manifest.tiles.len()).try_for_each(|k| self.tile(k).map(|_| ()))
    }

    /// The file of the `k`-th tile in the manifest, opened and checked against it.
    fn tile(&self, k: usize) -> Result<&FcatCatalog, CatalogError> {
        let t = &self.manifest.tiles[k];
        let path = self.dir.join(&t.file);
        self.opened[k]
            .get_or_init(|| {
                let cat = FcatCatalog::open(&path).map_err(|e| e.to_string())?;
                let m = cat.manifest();
                if m.fingerprint != t.fingerprint
                    || m.name != self.manifest.name
                    || m.release != self.manifest.release
                {
                    return Err(format!(
                        "{}: catalogue {} {} with fingerprint {}, the tile-set manifest lists {} \
                         {} with {}",
                        path.display(),
                        m.name,
                        m.release,
                        m.fingerprint,
                        self.manifest.name,
                        self.manifest.release,
                        t.fingerprint
                    ));
                }
                Ok(cat)
            })
            .as_ref()
            .map_err(|e| malformed(&path, e.clone()))
    }

    /// The bands that a cone of angular radius `reach` (radians) around `centre` touches.
    pub fn bands_for(&self, centre: SkyPos, reach: f64) -> RangeInclusive<u32> {
        let (_, dec) = centre.to_degrees();
        let r = reach.to_degrees();
        let lo = (dec - r).max(-90.0);
        let hi = (dec + r).min(90.0);
        self.manifest.band_of(lo)..=self.manifest.band_of(hi)
    }

    /// The reach of a cone of `radius` radians at `epoch`: the radius padded by the farthest
    /// that any star can have moved from its catalogue position.
    fn reach(&self, radius: f64, epoch: Epoch) -> f64 {
        radius + motion_pad(self.manifest.max_pm_mas_yr, [self.manifest.epoch; 2], epoch) + 1e-9
    }

    /// The bands that a cone needs and this folder doesn't hold.
    pub fn missing(&self, centre: SkyPos, radius: f64, epoch: Epoch) -> Vec<u32> {
        self.bands_for(centre, self.reach(radius, epoch))
            .filter(|b| !self.manifest.holds(*b))
            .collect()
    }

    fn position(&self, band: u32) -> Option<usize> {
        self.manifest
            .tiles
            .binary_search_by_key(&band, |t| t.band)
            .ok()
    }

    /// The tiles that a cone reads, or the error that names the bands it lacks.
    fn tiles_for(
        &self,
        centre: SkyPos,
        radius: f64,
        query: &StarQuery,
    ) -> Result<Vec<usize>, CatalogError> {
        let epoch = query.epoch.unwrap_or(Epoch::J2000);
        let bands = self.bands_for(centre, self.reach(radius, epoch));
        let mut found = Vec::new();
        let mut lacking = Vec::new();
        for b in bands {
            match self.position(b) {
                Some(k) => found.push(k),
                None if self.manifest.holds(b) => {}
                None => lacking.push(b),
            }
        }
        if query.strict && !lacking.is_empty() {
            let (ra, dec) = centre.to_degrees();
            let (lo, _) = self.manifest.band_range(lacking[0]);
            let (_, hi) = self
                .manifest
                .band_range(*lacking.last().expect("not empty"));
            let lacks = format!(
                "{} lacks the band files from declination {lo}° to {hi}°, which a search at RA \
                 {ra:.3}°, Dec {dec:.3}° needs.",
                self.dir.display()
            );
            if self.manifest.pack.is_empty() {
                return Err(CatalogError::NotFound(format!(
                    "{lacks} Copy those files into the folder, or split the whole catalogue \
                     again with fayde catalog split."
                )));
            }
            return Err(CatalogError::NotFound(format!(
                "{lacks} To download them, run: fayde data download {} --around {ra:.3},{:.3},{:.3}",
                self.manifest.pack,
                (lo + hi) / 2.0,
                (hi - lo) / 2.0
            )));
        }
        Ok(found)
    }
}

impl Catalog for TileCatalog {
    fn fingerprint(&self) -> Option<&str> {
        Some(&self.manifest.source_fingerprint)
    }

    fn reference_epoch(&self) -> Option<f64> {
        Some(self.manifest.epoch)
    }

    /// The name and release of the catalogue that the tiles were split from; when that file
    /// had no release, its fingerprint, so the tiles share the whole file's identity.
    fn id(&self) -> CatalogId {
        let release = if self.manifest.release.is_empty() {
            self.manifest.source_fingerprint.clone()
        } else {
            self.manifest.release.clone()
        };
        CatalogId {
            name: self.manifest.name.clone(),
            release,
            location: self.dir.display().to_string(),
        }
    }

    fn cone(
        &self,
        centre: SkyPos,
        radius: f64,
        query: &StarQuery,
    ) -> Result<Vec<Star>, CatalogError> {
        let mut out = Vec::new();
        for k in self.tiles_for(centre, radius, query)? {
            out.extend(self.tile(k)?.cone(centre, radius, query)?);
        }
        Ok(out)
    }

    fn cone_brightest(
        &self,
        centre: SkyPos,
        radius: f64,
        query: &StarQuery,
        n: usize,
    ) -> Result<Vec<Star>, CatalogError> {
        let mut out = Vec::new();
        for k in self.tiles_for(centre, radius, query)? {
            out.extend(self.tile(k)?.cone_brightest(centre, radius, query, n)?);
        }
        Ok(brightest_first(out, n))
    }

    fn scan(&self, query: &StarQuery, visit: &mut dyn FnMut(Star)) -> Result<(), CatalogError> {
        let held = (self.manifest.tiles.len() + self.manifest.empty.len()) as u32;
        if query.strict && held != self.manifest.bands() {
            return Err(CatalogError::NotFound(format!(
                "{} holds {held} of {} declination bands; a search of the whole sky needs all of \
                 them",
                self.dir.display(),
                self.manifest.bands()
            )));
        }
        for k in 0..self.manifest.tiles.len() {
            self.tile(k)?.scan(query, visit)?;
        }
        Ok(())
    }

    fn covers(&self, centre: SkyPos, radius: f64, epoch: Epoch) -> bool {
        self.missing(centre, radius, epoch).is_empty()
    }

    fn mag_limit(&self) -> Option<f32> {
        self.manifest.mag_limit
    }
}

/// Splits the `.fcat` file at `input` into bands of `band_deg` degrees (a multiple of 0.2°) in the
/// folder `out`, with their manifest. Each band keeps the file's name, release, epoch, credit and
/// license, and stores every star's identifier, so stars of a file numbered by record keep their
/// numbers. Bands without stars are listed as empty rather than written.
pub fn split(input: &Path, band_deg: f64, out: &Path) -> Result<TileManifest, CatalogError> {
    let Some(per_band) = zones_per_band(band_deg) else {
        return Err(CatalogError::InvalidQuery(format!(
            "band height {band_deg}° is not a multiple of 0.2° from 0.2° to 180°"
        )));
    };
    let cat = FcatCatalog::open(input)?;
    let m = cat.manifest().clone();
    let mut manifest = TileManifest {
        version: VERSION,
        name: m.name.clone(),
        release: m.release.clone(),
        source_fingerprint: m.fingerprint.clone(),
        epoch: m.epoch,
        mag_limit: m.mag_limit,
        band_deg,
        max_pm_mas_yr: m.max_pm_mas_yr,
        pack: String::new(),
        credit: m.credit.clone(),
        license: m.license.clone(),
        tiles: Vec::new(),
        empty: Vec::new(),
    };
    manifest
        .validate()
        .map_err(|reason| malformed(input, format!("can't be split into tiles: {reason}")))?;
    let io = |path: &Path| {
        let path = path.to_path_buf();
        move |source| CatalogError::Io { path, source }
    };
    std::fs::create_dir_all(out).map_err(io(out))?;
    let source = std::fs::canonicalize(input).map_err(io(input))?;
    let writes = (0..manifest.bands())
        .map(|b| out.join(tile_file(b)))
        .chain([out.join(MANIFEST)]);
    for path in writes {
        if std::fs::canonicalize(&path).is_ok_and(|p| p == source) {
            return Err(CatalogError::InvalidQuery(format!(
                "{} would overwrite the catalogue being split; choose another output folder",
                path.display()
            )));
        }
    }
    for band in 0..manifest.bands() {
        let first = band as usize * per_band;
        let span = cat.zone_span(first, (first + per_band).min(ZONES));
        if span.1 == span.0 {
            manifest.empty.push(band);
            continue;
        }
        let records = cat.records(span)?;
        let file = tile_file(band);
        let path = out.join(&file);
        let written = fcat::write(
            &path,
            records,
            &WriteMeta {
                name: m.name.clone(),
                release: m.release.clone(),
                source: m.source.clone(),
                columns: m.columns.clone(),
                band: m.band,
                epoch: m.epoch,
                mag_limit: m.mag_limit,
                store_ids: true,
                created_by: m.created_by.clone(),
                credit: m.credit.clone(),
                license: m.license.clone(),
            },
        )?;
        let bytes = std::fs::metadata(&path).map_err(io(&path))?.len();
        manifest.tiles.push(Tile {
            band,
            file,
            stars: written.stars,
            bytes,
            fingerprint: written.fingerprint,
        });
    }
    manifest.write(out).map_err(io(out))?;
    Ok(manifest)
}

#[cfg(test)]
mod tests;
