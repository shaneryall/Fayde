//! Fayde's own catalogue file (`.fcat`), written by `fayde catalog import` from any star table.
//!
//! One file holds a short text manifest and the stars sorted into cells of 0.2° in Dec by 1° in
//! RA, with an offset table, so a cone search reads only the cells it touches. This keeps large
//! tables, such as a magnitude-limited Gaia download, fast to open and light on memory.
//!
//! Layout (little-endian): `FAYDECAT`, u32 version, u32 manifest length, the manifest
//! (`key = value` lines), zero padding to a multiple of 8, `CELLS + 1` u64 record offsets, then
//! 48-byte records: u64 id, f64 RA and Dec (degrees, at the manifest epoch), f32 pmRA·cos Dec and
//! pmDec (mas/yr), f32 magnitude, f32 RA and Dec errors (mas), f32 proper-motion error (mas/yr).
//! Missing values are NaN.

use std::{
    fs::File,
    io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
};

use fayde_core::{Epoch, Portable, SkyPos};

use crate::{
    dense::{motion_pad, within, Row, Shape},
    propagate::propagate,
    Band, Catalog, CatalogError, CatalogId, Star, StarQuery,
};

pub const MAGIC: &[u8; 8] = b"FAYDECAT";
pub const VERSION: u32 = 1;
pub const ZONES: usize = 900;
pub const RA_BINS: usize = 360;
pub const CELLS: usize = ZONES * RA_BINS;
const ZONE_DEG: f64 = 0.2;
const BIN_DEG: f64 = 1.0;
pub const RECORD_BYTES: usize = 48;
/// Largest manifest a reader accepts, in bytes. A manifest holds about a dozen short lines, so
/// this is far above any real one; it bounds the memory a damaged or hostile header can claim.
/// Fayde choice.
const MAX_MANIFEST_BYTES: u64 = 1 << 20;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Record {
    pub id: u64,
    pub ra_deg: f64,
    pub dec_deg: f64,
    pub pm_mas_yr: [f32; 2],
    pub mag: f32,
    pub pos_err_mas: [f32; 2],
    pub pm_err_mas_yr: f32,
}

impl Record {
    fn encode(&self, out: &mut Vec<u8>) {
        out.extend(self.id.to_le_bytes());
        out.extend(self.ra_deg.to_le_bytes());
        out.extend(self.dec_deg.to_le_bytes());
        for v in [
            self.pm_mas_yr[0],
            self.pm_mas_yr[1],
            self.mag,
            self.pos_err_mas[0],
            self.pos_err_mas[1],
            self.pm_err_mas_yr,
        ] {
            out.extend(v.to_le_bytes());
        }
    }

    fn decode(b: &[u8]) -> Self {
        let u64_at = |k: usize| u64::from_le_bytes(b[k..k + 8].try_into().expect("8 bytes"));
        let f32_at = |k: usize| f32::from_le_bytes(b[k..k + 4].try_into().expect("4 bytes"));
        Self {
            id: u64_at(0),
            ra_deg: f64::from_bits(u64_at(8)),
            dec_deg: f64::from_bits(u64_at(16)),
            pm_mas_yr: [f32_at(24), f32_at(28)],
            mag: f32_at(32),
            pos_err_mas: [f32_at(36), f32_at(40)],
            pm_err_mas_yr: f32_at(44),
        }
    }

    fn row(&self, epoch: f32) -> Row {
        Row {
            id: self.id,
            ra_deg: self.ra_deg,
            dec_deg: self.dec_deg,
            epoch,
            pm_mas_yr: self.pm_mas_yr,
            pos_err_mas: self.pos_err_mas,
            central_epoch: [epoch; 2],
            pm_err_mas_yr: [self.pm_err_mas_yr; 2],
            mags: [self.mag, f32::NAN, f32::NAN],
        }
    }

    /// The record for a table row, with its position moved to `epoch`.
    pub fn from_row(row: &Row, epoch: f64) -> Self {
        let (mut ra, mut dec) = (row.ra_deg.rem_euclid(360.0), row.dec_deg);
        if row.has_proper_motion() && f64::from(row.epoch) != epoch {
            if let (Some(p), Some(from), Some(to)) = (
                SkyPos::from_degrees(ra, dec),
                Epoch::julian_year(f64::from(row.epoch)),
                Epoch::julian_year(epoch),
            ) {
                (ra, dec) = propagate(
                    p,
                    [f64::from(row.pm_mas_yr[0]), f64::from(row.pm_mas_yr[1])],
                    from,
                    to,
                )
                .to_degrees();
            }
        }
        Self {
            id: row.id,
            ra_deg: ra,
            dec_deg: dec,
            pm_mas_yr: row.pm_mas_yr,
            mag: row.mags[0],
            pos_err_mas: row.pos_err_mas,
            pm_err_mas_yr: row.pm_err_mas_yr[0].max(row.pm_err_mas_yr[1]),
        }
    }
}

fn zone_of(dec: f64) -> usize {
    (((dec + 90.0) / ZONE_DEG).floor() as i64).clamp(0, ZONES as i64 - 1) as usize
}

fn bin_of(ra: f64) -> usize {
    ((ra.rem_euclid(360.0) / BIN_DEG).floor() as i64).clamp(0, RA_BINS as i64 - 1) as usize
}

fn cell_of(r: &Record) -> usize {
    zone_of(r.dec_deg) * RA_BINS + bin_of(r.ra_deg)
}

/// Fraction of the sphere covered by the cells holding at least one star.
fn sky_fraction(offsets: &[u64]) -> f64 {
    let mut area = 0.0;
    for z in 0..ZONES {
        let lo = (-90.0 + z as f64 * ZONE_DEG).to_radians().psin();
        let hi = (-90.0 + (z + 1) as f64 * ZONE_DEG).to_radians().psin();
        let used = (0..RA_BINS)
            .filter(|b| offsets[z * RA_BINS + b + 1] > offsets[z * RA_BINS + b])
            .count();
        area += used as f64 * BIN_DEG.to_radians() * (hi - lo);
    }
    area / (4.0 * std::f64::consts::PI)
}

pub fn band_name(b: Band) -> &'static str {
    match b {
        Band::GaiaG => "Gaia G",
        Band::GaiaBP => "Gaia BP",
        Band::GaiaRP => "Gaia RP",
        Band::TychoVT => "Tycho VT",
        Band::TychoBT => "Tycho BT",
        Band::ApassB => "B",
        Band::ApassV => "V",
        Band::ApassG => "g",
        Band::ApassR => "r",
        Band::ApassI => "i",
        Band::TwoMassJ => "J",
        Band::TwoMassH => "H",
        Band::TwoMassK => "K",
        _ => "unspecified",
    }
}

fn band_from_name(s: &str) -> Band {
    [
        Band::GaiaG,
        Band::GaiaBP,
        Band::GaiaRP,
        Band::TychoVT,
        Band::TychoBT,
        Band::ApassB,
        Band::ApassV,
        Band::ApassG,
        Band::ApassR,
        Band::ApassI,
        Band::TwoMassJ,
        Band::TwoMassH,
        Band::TwoMassK,
    ]
    .into_iter()
    .find(|b| band_name(*b) == s)
    .unwrap_or(Band::Table)
}

/// The text manifest at the head of an `.fcat` file.
#[derive(Debug, Clone, PartialEq)]
pub struct Manifest {
    pub name: String,
    pub source: String,
    pub columns: String,
    pub band: Band,
    pub epoch: f64,
    pub stars: u64,
    pub mag_range: Option<[f32; 2]>,
    pub sky_fraction: f64,
    pub max_pm_mas_yr: f64,
    pub fingerprint: String,
    pub created_by: String,
}

impl Manifest {
    fn to_text(&self) -> String {
        let mags = self
            .mag_range
            .map_or("none".into(), |[a, b]| format!("{a} {b}"));
        format!(
            "name = {}\nsource = {}\ncolumns = {}\nband = {}\nepoch = {}\nstars = {}\n\
             magnitudes = {mags}\nsky_fraction = {}\nmax_pm_mas_yr = {}\nfingerprint = {}\n\
             created_by = {}\n",
            self.name.replace('\n', " "),
            self.source.replace('\n', " "),
            self.columns,
            band_name(self.band),
            self.epoch,
            self.stars,
            self.sky_fraction,
            self.max_pm_mas_yr,
            self.fingerprint,
            self.created_by,
        )
    }

    fn parse(text: &str) -> Option<Self> {
        let get = |k: &str| {
            text.lines().find_map(|l| {
                let (key, v) = l.split_once('=')?;
                (key.trim() == k).then(|| v.trim().to_string())
            })
        };
        let mag_range = get("magnitudes").and_then(|v| {
            let mut it = v.split_whitespace().map(|x| x.parse::<f32>().ok());
            Some([it.next()??, it.next()??])
        });
        Some(Self {
            name: get("name")?,
            source: get("source").unwrap_or_default(),
            columns: get("columns").unwrap_or_default(),
            band: band_from_name(&get("band").unwrap_or_default()),
            epoch: get("epoch")?.parse().ok()?,
            stars: get("stars")?.parse().ok()?,
            mag_range,
            sky_fraction: get("sky_fraction")?.parse().ok()?,
            max_pm_mas_yr: get("max_pm_mas_yr")?.parse().ok()?,
            fingerprint: get("fingerprint")?,
            created_by: get("created_by").unwrap_or_default(),
        })
    }
}

/// What to call the catalogue and where its stars came from.
#[derive(Debug, Clone, PartialEq)]
pub struct WriteMeta {
    pub name: String,
    pub source: String,
    pub columns: String,
    pub band: Band,
    pub epoch: f64,
    pub created_by: String,
}

fn fnv(hash: &mut u64, bytes: &[u8]) {
    for b in bytes {
        *hash ^= u64::from(*b);
        *hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
}

/// Write `records` (positions already at `meta.epoch`) to `path`.
pub fn write(
    path: impl AsRef<Path>,
    mut records: Vec<Record>,
    meta: &WriteMeta,
) -> Result<Manifest, CatalogError> {
    let path = path.as_ref();
    records.sort_by(|a, b| {
        cell_of(a)
            .cmp(&cell_of(b))
            .then(a.ra_deg.total_cmp(&b.ra_deg))
            .then(a.id.cmp(&b.id))
    });
    let mut offsets = vec![0u64; CELLS + 1];
    for r in &records {
        offsets[cell_of(r) + 1] += 1;
    }
    for k in 0..CELLS {
        offsets[k + 1] += offsets[k];
    }
    let mut body = Vec::with_capacity(records.len() * RECORD_BYTES);
    for r in &records {
        r.encode(&mut body);
    }
    let mut hash = 0xcbf2_9ce4_8422_2325u64;
    fnv(&mut hash, &body);
    let mags = records
        .iter()
        .map(|r| r.mag)
        .filter(|m| m.is_finite())
        .fold(None, |acc: Option<[f32; 2]>, m| {
            Some(acc.map_or([m, m], |[a, b]| [a.min(m), b.max(m)]))
        });
    let manifest = Manifest {
        name: meta.name.clone(),
        source: meta.source.clone(),
        columns: meta.columns.clone(),
        band: meta.band,
        epoch: meta.epoch,
        stars: records.len() as u64,
        mag_range: mags,
        sky_fraction: sky_fraction(&offsets),
        max_pm_mas_yr: records
            .iter()
            .filter(|r| r.pm_mas_yr.iter().all(|v| v.is_finite()))
            .map(|r| f64::from(r.pm_mas_yr[0]).phypot(f64::from(r.pm_mas_yr[1])))
            .fold(0.0, f64::max),
        fingerprint: format!("{hash:016x}"),
        created_by: meta.created_by.clone(),
    };
    let text = manifest.to_text();
    let io = |source| CatalogError::Io {
        path: path.into(),
        source,
    };
    let (file, tmp) = fayde_core::fsutil::create_temp_beside(path).map_err(io)?;
    let mut w = BufWriter::new(file);
    let mut head = Vec::new();
    head.extend(MAGIC);
    head.extend(VERSION.to_le_bytes());
    head.extend((text.len() as u32).to_le_bytes());
    head.extend(text.as_bytes());
    while head.len() % 8 != 0 {
        head.push(0);
    }
    let result = (|| {
        w.write_all(&head)?;
        for o in &offsets {
            w.write_all(&o.to_le_bytes())?;
        }
        w.write_all(&body)?;
        w.into_inner().map_err(|e| e.into_error())?.sync_all()?;
        std::fs::rename(&tmp, path)
    })();
    if let Err(e) = result {
        let _ = std::fs::remove_file(&tmp);
        return Err(io(e));
    }
    Ok(manifest)
}

/// Whether the file at `path` starts like an `.fcat` file.
pub fn is_fcat(path: &Path) -> bool {
    let mut magic = [0u8; 8];
    File::open(path)
        .and_then(|mut f| f.read_exact(&mut magic))
        .is_ok_and(|()| &magic == MAGIC)
}

pub struct FcatCatalog {
    path: PathBuf,
    manifest: Manifest,
    offsets: Vec<u64>,
    data_start: u64,
}

fn malformed(path: &Path, reason: impl Into<String>) -> CatalogError {
    CatalogError::Malformed {
        path: path.into(),
        reason: reason.into(),
    }
}

impl FcatCatalog {
    pub fn open(path: impl AsRef<Path>) -> Result<Self, CatalogError> {
        let path = path.as_ref();
        let io = |source| CatalogError::Io {
            path: path.into(),
            source,
        };
        let mut f = BufReader::new(File::open(path).map_err(io)?);
        let mut head = [0u8; 16];
        f.read_exact(&mut head).map_err(io)?;
        if &head[..8] != MAGIC {
            return Err(malformed(path, "not a Fayde catalogue file"));
        }
        let version = u32::from_le_bytes(head[8..12].try_into().expect("4 bytes"));
        if version != VERSION {
            let made_by = if version > VERSION {
                "a newer Fayde"
            } else {
                "an older Fayde"
            };
            return Err(malformed(
                path,
                format!(
                    "this .fcat file is format version {version}, made by {made_by}; this Fayde \
                     reads version {VERSION}. Import the catalogue again with this Fayde \
                     (fayde catalog import), or use the Fayde that made the file"
                ),
            ));
        }
        let file_len = f.get_ref().metadata().map_err(io)?.len();
        let damaged = || malformed(path, "file is truncated or damaged; import the table again");
        let len = u64::from(u32::from_le_bytes(
            head[12..16].try_into().expect("4 bytes"),
        ));
        if len > MAX_MANIFEST_BYTES || 16 + len > file_len {
            return Err(damaged());
        }
        let len = len as usize;
        let mut text = vec![0u8; len];
        f.read_exact(&mut text).map_err(io)?;
        let manifest = std::str::from_utf8(&text)
            .ok()
            .and_then(Manifest::parse)
            .ok_or_else(|| malformed(path, "unreadable manifest"))?;
        let table_start = (16 + len).next_multiple_of(8) as u64;
        f.seek(SeekFrom::Start(table_start)).map_err(io)?;
        let mut raw = vec![0u8; (CELLS + 1) * 8];
        f.read_exact(&mut raw).map_err(io)?;
        let offsets: Vec<u64> = raw
            .chunks_exact(8)
            .map(|c| u64::from_le_bytes(c.try_into().expect("8 bytes")))
            .collect();
        let data_start = table_start + raw.len() as u64;
        let stars = offsets[CELLS];
        let expected_len = stars
            .checked_mul(RECORD_BYTES as u64)
            .and_then(|n| n.checked_add(data_start));
        if stars != manifest.stars
            || offsets.windows(2).any(|w| w[0] > w[1])
            || expected_len != Some(file_len)
        {
            return Err(damaged());
        }
        Ok(Self {
            path: path.into(),
            manifest,
            offsets,
            data_start,
        })
    }

    pub fn manifest(&self) -> &Manifest {
        &self.manifest
    }

    fn bands(&self) -> [Band; 3] {
        [self.manifest.band, Band::Default, Band::Default]
    }

    fn read_span(
        &self,
        f: &mut File,
        lo: u64,
        hi: u64,
        buf: &mut Vec<u8>,
    ) -> Result<(), CatalogError> {
        buf.resize(((hi - lo) as usize) * RECORD_BYTES, 0);
        f.seek(SeekFrom::Start(self.data_start + lo * RECORD_BYTES as u64))
            .and_then(|_| f.read_exact(buf))
            .map_err(|source| CatalogError::Io {
                path: self.path.clone(),
                source,
            })
    }

    /// Record spans `(first, end)` that can hold stars within `reach` of the centre.
    fn spans(&self, centre: SkyPos, reach: f64) -> Vec<(u64, u64)> {
        let (ra0, dec0) = centre.to_degrees();
        let r = reach.to_degrees();
        let mut out: Vec<(u64, u64)> = Vec::new();
        let mut push = |cell_lo: usize, cell_hi: usize| {
            let (a, b) = (self.offsets[cell_lo], self.offsets[cell_hi + 1]);
            if b > a {
                match out.last_mut() {
                    Some(last) if last.1 == a => last.1 = b,
                    _ => out.push((a, b)),
                }
            }
        };
        for z in zone_of(dec0 - r)..=zone_of(dec0 + r) {
            let lo = -90.0 + z as f64 * ZONE_DEG;
            let edge = lo.abs().max((lo + ZONE_DEG).abs());
            let s = reach.psin() / edge.to_radians().pcos();
            let row = z * RA_BINS;
            if dec0.abs() + r >= 90.0 || edge >= 90.0 || s >= 1.0 || r >= 90.0 {
                push(row, row + RA_BINS - 1);
                continue;
            }
            let half = s.pasin().to_degrees() + 1e-9;
            let (a, b) = (ra0 - half, ra0 + half);
            if b - a >= 360.0 - BIN_DEG {
                push(row, row + RA_BINS - 1);
                continue;
            }
            let (ba, bb) = (bin_of(a), bin_of(b));
            if ba <= bb {
                push(row + ba, row + bb);
            } else {
                push(row, row + bb);
                push(row + ba, row + RA_BINS - 1);
            }
        }
        out
    }
}

impl Catalog for FcatCatalog {
    fn id(&self) -> CatalogId {
        CatalogId {
            name: self.manifest.name.clone(),
            release: self.manifest.fingerprint.clone(),
            location: self.path.display().to_string(),
        }
    }

    fn cone(
        &self,
        centre: SkyPos,
        radius: f64,
        query: &StarQuery,
    ) -> Result<Vec<Star>, CatalogError> {
        if !radius.is_finite() || radius < 0.0 {
            return Err(CatalogError::InvalidQuery(format!("radius {radius} rad")));
        }
        let target = query.epoch.unwrap_or(Epoch::J2000);
        let reach = radius
            + motion_pad(
                self.manifest.max_pm_mas_yr,
                [self.manifest.epoch; 2],
                target,
            )
            + 1e-9;
        let bands = self.bands();
        let shape = Shape { bands: &bands };
        let c = centre.to_unit_vector().0;
        let epoch = self.manifest.epoch as f32;
        let mut f = File::open(&self.path).map_err(|source| CatalogError::Io {
            path: self.path.clone(),
            source,
        })?;
        let mut buf = Vec::new();
        let mut out = Vec::new();
        for (lo, hi) in self.spans(centre, reach) {
            self.read_span(&mut f, lo, hi, &mut buf)?;
            for b in buf.chunks_exact(RECORD_BYTES) {
                if let Some((star, v)) = shape.star(&Record::decode(b).row(epoch), query) {
                    if within(v, c, radius) {
                        out.push(star);
                    }
                }
            }
        }
        Ok(out)
    }

    fn scan(&self, query: &StarQuery, visit: &mut dyn FnMut(Star)) -> Result<(), CatalogError> {
        let bands = self.bands();
        let shape = Shape { bands: &bands };
        let epoch = self.manifest.epoch as f32;
        let mut f = File::open(&self.path).map_err(|source| CatalogError::Io {
            path: self.path.clone(),
            source,
        })?;
        let total = self.offsets[CELLS];
        let mut buf = Vec::new();
        let step = 1 << 16;
        let mut at = 0;
        while at < total {
            let end = (at + step).min(total);
            self.read_span(&mut f, at, end, &mut buf)?;
            for b in buf.chunks_exact(RECORD_BYTES) {
                if let Some((star, _)) = shape.star(&Record::decode(b).row(epoch), query) {
                    visit(star);
                }
            }
            at = end;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(id: u64, ra: f64, dec: f64) -> Record {
        Record {
            id,
            ra_deg: ra,
            dec_deg: dec,
            pm_mas_yr: [f32::NAN; 2],
            mag: 10.0 + (id % 7) as f32,
            pos_err_mas: [0.1; 2],
            pm_err_mas_yr: 0.1,
        }
    }

    fn meta() -> WriteMeta {
        WriteMeta {
            name: "grid".into(),
            source: "test".into(),
            columns: "ra dec mag".into(),
            band: Band::GaiaG,
            epoch: 2016.0,
            created_by: "test".into(),
        }
    }

    #[test]
    fn round_trip_and_cones_match_brute_force() {
        let mut recs = Vec::new();
        let mut id = 0;
        let mut dec = -89.95;
        while dec < 90.0 {
            let mut ra = 0.0;
            while ra < 360.0 {
                id += 1;
                recs.push(rec(id, ra, dec));
                ra += 2.7;
            }
            dec += 1.3;
        }
        let path = std::env::temp_dir().join(format!("fayde-fcat-{}.fcat", std::process::id()));
        let m = write(&path, recs.clone(), &meta()).unwrap();
        assert_eq!(m.stars, recs.len() as u64);
        assert!(is_fcat(&path));
        let cat = FcatCatalog::open(&path).unwrap();
        assert_eq!(cat.manifest(), &m);
        assert_eq!(cat.id().release, m.fingerprint);
        let mut n = 0;
        cat.scan(&StarQuery::default(), &mut |_| n += 1).unwrap();
        assert_eq!(n, recs.len());
        for (ra, dec, r) in [
            (0.2, 0.0, 3.0),
            (359.5, 40.0, 2.0),
            (120.0, 88.0, 5.0),
            (300.0, -89.5, 1.0),
            (45.0, 10.0, 30.0),
        ] {
            let c = SkyPos::from_degrees(ra, dec).unwrap();
            let r = f64::to_radians(r);
            let mut got: Vec<u64> = cat
                .cone(c, r, &StarQuery::default())
                .unwrap()
                .iter()
                .map(|s| s.id)
                .collect();
            got.sort();
            let want: Vec<u64> = recs
                .iter()
                .filter(|w| c.separation(SkyPos::from_degrees(w.ra_deg, w.dec_deg).unwrap()) <= r)
                .map(|w| w.id)
                .collect();
            assert_eq!(got, want, "cone at {ra},{dec}");
        }
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn refuses_another_format_version_and_says_what_to_do() {
        let path = std::env::temp_dir().join(format!("fayde-fcat-v2-{}.fcat", std::process::id()));
        write(&path, vec![rec(1, 10.0, 10.0)], &meta()).unwrap();
        let mut bytes = std::fs::read(&path).unwrap();
        bytes[8..12].copy_from_slice(&(VERSION + 1).to_le_bytes());
        std::fs::write(&path, bytes).unwrap();
        let e = FcatCatalog::open(&path).err().unwrap().to_string();
        assert!(e.contains("made by a newer Fayde"), "{e}");
        assert!(e.contains("fayde catalog import"), "{e}");
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn a_header_claiming_a_huge_manifest_is_refused_before_reading_it() {
        let path =
            std::env::temp_dir().join(format!("fayde-fcat-huge-{}.fcat", std::process::id()));
        let mut bytes = MAGIC.to_vec();
        bytes.extend_from_slice(&VERSION.to_le_bytes());
        bytes.extend_from_slice(&0xff00_0000u32.to_le_bytes());
        bytes.extend_from_slice(&[0xff; 16]);
        std::fs::write(&path, bytes).unwrap();
        let e = FcatCatalog::open(&path).err().unwrap().to_string();
        assert!(e.contains("truncated or damaged"), "{e}");
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn a_star_count_whose_size_wraps_around_is_refused() {
        let path =
            std::env::temp_dir().join(format!("fayde-fcat-wrap-{}.fcat", std::process::id()));
        write(&path, vec![rec(1, 10.0, 10.0)], &meta()).unwrap();
        let bytes = std::fs::read(&path).unwrap();
        let len = u32::from_le_bytes(bytes[12..16].try_into().unwrap()) as usize;
        let table_start = (16 + len).next_multiple_of(8);
        let table_end = table_start + (CELLS + 1) * 8;
        // huge × 48 wraps to 48 in 64 bits, so a wrapping size check would match the file.
        let huge: u64 = 1 + (1 << 60);
        let text = std::str::from_utf8(&bytes[16..16 + len])
            .unwrap()
            .replace("stars = 1\n", &format!("stars = {huge}\n"));
        let mut out = MAGIC.to_vec();
        out.extend_from_slice(&VERSION.to_le_bytes());
        out.extend_from_slice(&(text.len() as u32).to_le_bytes());
        out.extend_from_slice(text.as_bytes());
        out.resize((16 + text.len()).next_multiple_of(8), 0);
        for c in bytes[table_start..table_end].chunks_exact(8) {
            let o = u64::from_le_bytes(c.try_into().unwrap());
            out.extend_from_slice(&if o == 1 { huge } else { o }.to_le_bytes());
        }
        out.extend_from_slice(&bytes[table_end..]);
        std::fs::write(&path, out).unwrap();
        let e = FcatCatalog::open(&path).err().unwrap().to_string();
        assert!(e.contains("truncated or damaged"), "{e}");
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn rejects_a_truncated_file() {
        let path = std::env::temp_dir().join(format!("fayde-fcat-cut-{}.fcat", std::process::id()));
        write(&path, vec![rec(1, 10.0, 10.0), rec(2, 11.0, 10.0)], &meta()).unwrap();
        let len = std::fs::metadata(&path).unwrap().len();
        let f = std::fs::OpenOptions::new().write(true).open(&path).unwrap();
        f.set_len(len - 10).unwrap();
        let e = FcatCatalog::open(&path).err().unwrap().to_string();
        assert!(e.contains("truncated"), "{e}");
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn moves_rows_to_the_file_epoch() {
        let row = Row {
            id: 1,
            ra_deg: 10.0,
            dec_deg: 0.0,
            epoch: 2000.0,
            pm_mas_yr: [0.0, 3600.0],
            pos_err_mas: [1.0; 2],
            central_epoch: [2000.0; 2],
            pm_err_mas_yr: [1.0; 2],
            mags: [9.0, f32::NAN, f32::NAN],
        };
        let r = Record::from_row(&row, 2010.0);
        assert!((r.dec_deg * 3600.0 - 36.0).abs() < 1e-6, "{}", r.dec_deg);
    }
}
