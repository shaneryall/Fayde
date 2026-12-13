//! Fayde's own catalogue file (`.fcat`), written by `fayde catalog import` from any star table.
//!
//! One file holds a short text manifest and the stars sorted into cells of 0.2° in Dec by 1° in
//! RA, with an offset table, so a cone search reads only the cells it touches. This keeps large
//! tables, such as an all-sky Gaia download, fast to open and light on memory.
//!
//! Layout (little-endian): `FAYDECAT`, u32 version, u32 manifest length, the manifest
//! (`key = value` lines), zero padding to a multiple of 8, `CELLS + 1` u64 record offsets, then
//! 16-byte star records of fixed-point values at the manifest epoch (see [`Record::encode`]), then
//! a u64 catalogue identifier per star unless the manifest says `ids = record numbers`, then the
//! proper motions too large for a record (16 bytes each: u64 record number, f32 pmRA·cos Dec and
//! pmDec in mas/yr). The format version is 2: development builds of Fayde wrote a version 1 with
//! 48-byte records, which [`FcatCatalog::open`] refuses with a message to import the table
//! again. docs/fcat.md describes the format.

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
/// The format version that [`write()`] writes and [`FcatCatalog::open`] reads.
pub const VERSION: u32 = 2;
pub const ZONES: usize = 900;
pub const RA_BINS: usize = 360;
pub const CELLS: usize = ZONES * RA_BINS;
pub(crate) const ZONE_DEG: f64 = 0.2;
const BIN_DEG: f64 = 1.0;
/// Bytes per star record.
pub const RECORD_BYTES: usize = 16;
const ID_BYTES: usize = 8;
const ESCAPE_BYTES: usize = 16;
/// Largest manifest a reader accepts, in bytes. A manifest holds about a dozen short lines, so
/// this is far above any real one; it bounds the memory a damaged or hostile header can claim.
/// Fayde choice.
const MAX_MANIFEST_BYTES: u64 = 1 << 20;

/// Position unit of a record: 2⁻³² of a turn, 360°/2³² ≈ 0.302 mas. It is 45 × 2⁻²⁹
/// degrees, so its product with any 32-bit integer is exact in f64 and a decoded position
/// encodes back to the same integer. Rounding moves a star by at most half a unit, 0.151 mas
/// (RMS 0.087 mas per axis), below Gaia DR3's errors grown to any epoch after 2017 and far below
/// the milliarcseconds that a centroid on a 0.1″ pixel resolves. Fayde choice, see
/// docs/fcat.md.
const POS_UNIT_DEG: f64 = 360.0 / 4_294_967_296.0;
/// Version-2 proper motions are stored in units of 1/40 mas/yr (0.025 mas/yr), so rounding
/// moves a star by at most 0.125 mas over ten years; ±32,767 units hold ±819 mas/yr, and faster
/// stars go to the escape table (715 of the 78 million Gaia DR3 stars at G ≤ 16). Fayde choice,
/// see docs/fcat.md.
const PM_STEPS_PER_MAS_YR: f64 = 40.0;
/// Version-2 magnitudes are stored in millimagnitudes. Fayde choice, see docs/fcat.md.
const MAG_STEPS: f64 = 1000.0;
/// The i16 value that marks a missing magnitude, or a proper motion that isn't in the record.
const ABSENT: i16 = i16::MIN;
/// Value of error code 2, in mas or mas/yr. Code `k ≥ 2` stands for `ERR_FLOOR × 2^((k − 2)/8)`,
/// from 0.001 up to about 3.3 × 10⁶, so the nearest code is within 4.4% of the error. Fayde
/// choice, see docs/fcat.md.
const ERR_FLOOR: f64 = 0.001;
/// 2^(r/8) for r = 0 to 7, written out so that decoding an error code doesn't depend on the
/// platform's `powf`.
const EIGHTHS: [f64; 8] = [
    1.0,
    1.090_507_732_665_257_7,
    1.189_207_115_002_721,
    1.296_839_554_651_009_6,
    std::f64::consts::SQRT_2,
    1.542_210_825_407_940_7,
    1.681_792_830_507_429,
    1.834_008_086_409_342_4,
];

/// One star of an `.fcat` file. `pos_err_mas` holds the RA and Dec errors; the file stores their
/// root mean square, which the reader gives for both. `pm_err_mas_yr` is the root mean square of
/// the two proper-motion errors.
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

fn rms(a: f32, b: f32) -> f32 {
    match (a.is_finite(), b.is_finite()) {
        (true, true) => (0.5 * (f64::from(a).ppowi(2) + f64::from(b).ppowi(2))).sqrt() as f32,
        (true, false) => a,
        (false, true) => b,
        (false, false) => f32::NAN,
    }
}

fn err_value(code: u8) -> f32 {
    match code {
        0 => f32::NAN,
        1 => 0.0,
        k => {
            let s = u32::from(k) - 2;
            (ERR_FLOOR * f64::from(1u32 << (s / 8)) * EIGHTHS[(s % 8) as usize]) as f32
        }
    }
}

/// The error code nearest `v` on a logarithmic scale: 0 for a missing or negative error, 1 for
/// zero.
fn err_code(v: f32) -> u8 {
    if v.is_nan() || v < 0.0 {
        return 0;
    }
    if v == 0.0 {
        return 1;
    }
    let (mut lo, mut hi) = (2u8, 255u8);
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        let edge = (f64::from(err_value(mid)) * f64::from(err_value(mid + 1))).sqrt();
        if f64::from(v) <= edge {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    lo
}

fn pm_steps(v: f32) -> Option<i16> {
    let q = (f64::from(v) * PM_STEPS_PER_MAS_YR).round();
    (q.abs() <= f64::from(i16::MAX)).then_some(q as i16)
}

fn i16_at(b: &[u8], k: usize) -> i16 {
    i16::from_le_bytes([b[k], b[k + 1]])
}

impl Record {
    /// The 16-byte record, and the proper motion when it is too large for the record.
    ///
    /// | Bytes | Type | Content |
    /// |---|---|---|
    /// | 0–3 | u32 | RA in units of 2⁻³² turn, from 0 |
    /// | 4–7 | i32 | Dec in units of 2⁻³² turn, from −2³⁰ (−90°) to 2³⁰ (+90°) |
    /// | 8–11 | 2 × i16 | pmRA·cos Dec and pmDec in units of 0.025 mas/yr; both −32,768 when the record doesn't hold them |
    /// | 12–13 | i16 | magnitude in millimagnitudes; −32,768 when missing |
    /// | 14 | u8 | code of the RMS of the RA and Dec errors |
    /// | 15 | u8 | code of the RMS of the two proper-motion errors |
    ///
    /// The id is stored apart from the record.
    pub fn encode(&self) -> ([u8; RECORD_BYTES], Option<[f32; 2]>) {
        let ra =
            ((self.ra_deg.rem_euclid(360.0) / POS_UNIT_DEG).round() as u64 % (1u64 << 32)) as u32;
        let dec = (self.dec_deg.clamp(-90.0, 90.0) / POS_UNIT_DEG).round() as i32;
        let [pa, pd] = self.pm_mas_yr;
        let (pm, escape) = if pa.is_finite() && pd.is_finite() {
            match (pm_steps(pa), pm_steps(pd)) {
                (Some(a), Some(d)) => ([a, d], None),
                _ => ([ABSENT; 2], Some([pa, pd])),
            }
        } else {
            ([ABSENT; 2], None)
        };
        let mag = if self.mag.is_finite() {
            (f64::from(self.mag) * MAG_STEPS)
                .round()
                .clamp(-f64::from(i16::MAX), f64::from(i16::MAX)) as i16
        } else {
            ABSENT
        };
        let mut b = [0u8; RECORD_BYTES];
        b[0..4].copy_from_slice(&ra.to_le_bytes());
        b[4..8].copy_from_slice(&dec.to_le_bytes());
        b[8..10].copy_from_slice(&pm[0].to_le_bytes());
        b[10..12].copy_from_slice(&pm[1].to_le_bytes());
        b[12..14].copy_from_slice(&mag.to_le_bytes());
        b[14] = err_code(rms(self.pos_err_mas[0], self.pos_err_mas[1]));
        b[15] = err_code(self.pm_err_mas_yr);
        (b, escape)
    }

    /// The star of a record with identifier `id`. `escape` gives the proper motion
    /// from the escape table; it is called only when the record doesn't hold one.
    pub fn decode(b: &[u8], id: u64, escape: impl FnOnce() -> Option<[f32; 2]>) -> Self {
        let ra = u32::from_le_bytes(b[0..4].try_into().expect("4 bytes"));
        let dec = i32::from_le_bytes(b[4..8].try_into().expect("4 bytes"));
        let (pa, pd) = (i16_at(b, 8), i16_at(b, 10));
        let pm_mas_yr = if pa == ABSENT {
            escape().unwrap_or([f32::NAN; 2])
        } else {
            [pa, pd].map(|v| (f64::from(v) / PM_STEPS_PER_MAS_YR) as f32)
        };
        let mag = i16_at(b, 12);
        let pos_err = err_value(b[14]);
        Self {
            id,
            ra_deg: f64::from(ra) * POS_UNIT_DEG,
            dec_deg: f64::from(dec) * POS_UNIT_DEG,
            pm_mas_yr,
            mag: if mag == ABSENT {
                f32::NAN
            } else {
                (f64::from(mag) / MAG_STEPS) as f32
            },
            pos_err_mas: [pos_err; 2],
            pm_err_mas_yr: err_value(b[15]),
        }
    }

    /// The record as the file gives it back.
    pub fn quantized(&self) -> Self {
        let (b, escape) = self.encode();
        Self::decode(&b, self.id, || escape)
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
            pm_err_mas_yr: rms(row.pm_err_mas_yr[0], row.pm_err_mas_yr[1]),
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

const IDS_STORED: &str = "stored";
const IDS_NUMBERED: &str = "record numbers";

/// The text manifest at the head of an `.fcat` file.
#[derive(Debug, Clone, PartialEq)]
pub struct Manifest {
    pub name: String,
    /// The catalogue's data release, for example `DR3`; empty when the import didn't name one.
    pub release: String,
    pub source: String,
    pub columns: String,
    pub band: Band,
    pub epoch: f64,
    pub stars: u64,
    pub mag_range: Option<[f32; 2]>,
    /// The magnitude limit that the import applied, if any.
    pub mag_limit: Option<f32>,
    pub sky_fraction: f64,
    pub max_pm_mas_yr: f64,
    /// Whether the file stores each star's catalogue identifier. When it doesn't, a star's
    /// identifier is its record number, counting from 0.
    pub ids_stored: bool,
    /// How many proper motions the escape table holds.
    pub pm_escapes: u64,
    pub fingerprint: String,
    pub created_by: String,
    /// The credit line that the catalogue's providers ask for; empty when none was given.
    pub credit: String,
    /// The license of the catalogue's data; empty when none was given.
    pub license: String,
}

fn one_line(s: &str) -> String {
    s.replace(['\n', '\r'], " ")
}

impl Manifest {
    fn to_text(&self) -> String {
        let mut lines = vec![format!("name = {}", one_line(&self.name))];
        if !self.release.is_empty() {
            lines.push(format!("release = {}", one_line(&self.release)));
        }
        lines.push(format!("source = {}", one_line(&self.source)));
        lines.push(format!("columns = {}", one_line(&self.columns)));
        lines.push(format!("band = {}", band_name(self.band)));
        lines.push(format!("epoch = {}", self.epoch));
        lines.push(format!("stars = {}", self.stars));
        lines.push(format!(
            "magnitudes = {}",
            self.mag_range
                .map_or("none".into(), |[a, b]| format!("{a} {b}"))
        ));
        if let Some(m) = self.mag_limit {
            lines.push(format!("mag_limit = {m}"));
        }
        lines.push(format!("sky_fraction = {}", self.sky_fraction));
        lines.push(format!("max_pm_mas_yr = {}", self.max_pm_mas_yr));
        lines.push(format!(
            "ids = {}",
            if self.ids_stored {
                IDS_STORED
            } else {
                IDS_NUMBERED
            }
        ));
        lines.push(format!("pm_escapes = {}", self.pm_escapes));
        lines.push(format!("fingerprint = {}", self.fingerprint));
        lines.push(format!("created_by = {}", one_line(&self.created_by)));
        if !self.credit.is_empty() {
            lines.push(format!("credit = {}", one_line(&self.credit)));
        }
        if !self.license.is_empty() {
            lines.push(format!("license = {}", one_line(&self.license)));
        }
        lines.join("\n") + "\n"
    }

    /// The manifest, or `None` when a required key is missing or unreadable.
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
        let ids_stored = match get("ids")?.as_str() {
            IDS_STORED => true,
            IDS_NUMBERED => false,
            _ => return None,
        };
        Some(Self {
            name: get("name")?,
            release: get("release").unwrap_or_default(),
            source: get("source").unwrap_or_default(),
            columns: get("columns").unwrap_or_default(),
            band: band_from_name(&get("band").unwrap_or_default()),
            epoch: get("epoch")?.parse().ok()?,
            stars: get("stars")?.parse().ok()?,
            mag_range,
            mag_limit: get("mag_limit").and_then(|v| v.parse().ok()),
            sky_fraction: get("sky_fraction")?.parse().ok()?,
            max_pm_mas_yr: get("max_pm_mas_yr")?.parse().ok()?,
            ids_stored,
            pm_escapes: get("pm_escapes")?.parse().ok()?,
            fingerprint: get("fingerprint")?,
            created_by: get("created_by").unwrap_or_default(),
            credit: get("credit").unwrap_or_default(),
            license: get("license").unwrap_or_default(),
        })
    }
}

/// What to call the catalogue, where its stars came from, and what the file stores.
#[derive(Debug, Clone, PartialEq)]
pub struct WriteMeta {
    pub name: String,
    pub release: String,
    pub source: String,
    pub columns: String,
    pub band: Band,
    pub epoch: f64,
    pub mag_limit: Option<f32>,
    /// Store each star's identifier (8 bytes per star); when false, stars are numbered by record.
    pub store_ids: bool,
    pub created_by: String,
    pub credit: String,
    pub license: String,
}

pub(crate) fn fnv(hash: &mut u64, bytes: &[u8]) {
    for b in bytes {
        *hash ^= u64::from(*b);
        *hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
}

/// Bytes of the escape table entry for record `number`.
fn escape_bytes(number: u64, pm: [f32; 2]) -> [u8; ESCAPE_BYTES] {
    let mut b = [0u8; ESCAPE_BYTES];
    b[0..8].copy_from_slice(&number.to_le_bytes());
    b[8..12].copy_from_slice(&pm[0].to_le_bytes());
    b[12..16].copy_from_slice(&pm[1].to_le_bytes());
    b
}

/// Write `records` (positions already at `meta.epoch`) to `path`.
///
/// Every value is first rounded as the file stores it ([`Record::quantized`]), so the cells,
/// the manifest's magnitude range and largest proper motion, and the cone searches all see the
/// stars as a reader decodes them. Within a cell, stars are sorted by RA, then by identifier.
pub fn write(
    path: impl AsRef<Path>,
    records: Vec<Record>,
    meta: &WriteMeta,
) -> Result<Manifest, CatalogError> {
    let path = path.as_ref();
    let mut records: Vec<Record> = records.into_iter().map(|r| r.quantized()).collect();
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
    let mut hash = 0xcbf2_9ce4_8422_2325u64;
    let mut escapes = Vec::new();
    for (n, r) in records.iter().enumerate() {
        let (b, escape) = r.encode();
        fnv(&mut hash, &b);
        if let Some(pm) = escape {
            escapes.extend(escape_bytes(n as u64, pm));
        }
    }
    if meta.store_ids {
        for r in &records {
            fnv(&mut hash, &r.id.to_le_bytes());
        }
    }
    fnv(&mut hash, &escapes);
    let mags = records
        .iter()
        .map(|r| r.mag)
        .filter(|m| m.is_finite())
        .fold(None, |acc: Option<[f32; 2]>, m| {
            Some(acc.map_or([m, m], |[a, b]| [a.min(m), b.max(m)]))
        });
    let manifest = Manifest {
        name: meta.name.clone(),
        release: meta.release.clone(),
        source: meta.source.clone(),
        columns: meta.columns.clone(),
        band: meta.band,
        epoch: meta.epoch,
        stars: records.len() as u64,
        mag_range: mags,
        mag_limit: meta.mag_limit,
        sky_fraction: sky_fraction(&offsets),
        max_pm_mas_yr: records
            .iter()
            .filter(|r| r.pm_mas_yr.iter().all(|v| v.is_finite()))
            .map(|r| f64::from(r.pm_mas_yr[0]).phypot(f64::from(r.pm_mas_yr[1])))
            .fold(0.0, f64::max),
        ids_stored: meta.store_ids,
        pm_escapes: (escapes.len() / ESCAPE_BYTES) as u64,
        fingerprint: format!("{hash:016x}"),
        created_by: meta.created_by.clone(),
        credit: meta.credit.clone(),
        license: meta.license.clone(),
    };
    let text = manifest.to_text();
    let io = |source| CatalogError::Io {
        path: path.into(),
        source,
    };
    let (file, tmp) = fayde_core::fsutil::create_temp_beside(path).map_err(io)?;
    let mut w = BufWriter::with_capacity(1 << 20, file);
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
        for r in &records {
            w.write_all(&r.encode().0)?;
        }
        if meta.store_ids {
            for r in &records {
                w.write_all(&r.id.to_le_bytes())?;
            }
        }
        w.write_all(&escapes)?;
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
    /// Where the identifiers start; `None` when stars are numbered by record.
    ids_start: Option<u64>,
    /// The escape table: record numbers, strictly increasing, and their proper motions.
    escapes: Vec<(u64, [f32; 2])>,
}

fn malformed(path: &Path, reason: impl Into<String>) -> CatalogError {
    CatalogError::Malformed {
        path: path.into(),
        reason: reason.into(),
    }
}

/// Buffers that one cone search or scan reuses from span to span.
#[derive(Default)]
struct Buffers {
    records: Vec<u8>,
    ids: Vec<u8>,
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
        if table_start + ((CELLS + 1) * 8) as u64 > file_len {
            return Err(damaged());
        }
        f.seek(SeekFrom::Start(table_start)).map_err(io)?;
        let mut raw = vec![0u8; (CELLS + 1) * 8];
        f.read_exact(&mut raw).map_err(io)?;
        let offsets: Vec<u64> = raw
            .chunks_exact(8)
            .map(|c| u64::from_le_bytes(c.try_into().expect("8 bytes")))
            .collect();
        let data_start = table_start + raw.len() as u64;
        let stars = offsets[CELLS];
        let record_bytes = RECORD_BYTES as u64;
        let id_bytes = if manifest.ids_stored { ID_BYTES } else { 0 } as u64;
        let body = stars.checked_mul(record_bytes);
        let ids = stars.checked_mul(id_bytes);
        let escapes_len = manifest.pm_escapes.checked_mul(ESCAPE_BYTES as u64);
        let expected_len = body
            .zip(ids)
            .zip(escapes_len)
            .and_then(|((b, i), e)| data_start.checked_add(b)?.checked_add(i)?.checked_add(e));
        if stars != manifest.stars
            || offsets.windows(2).any(|w| w[0] > w[1])
            || expected_len != Some(file_len)
        {
            return Err(damaged());
        }
        let ids_start = manifest
            .ids_stored
            .then(|| data_start + stars * record_bytes);
        let escapes_at = data_start + stars * (record_bytes + id_bytes);
        let mut raw = vec![0u8; (manifest.pm_escapes as usize) * ESCAPE_BYTES];
        f.seek(SeekFrom::Start(escapes_at)).map_err(io)?;
        f.read_exact(&mut raw).map_err(io)?;
        let escapes: Vec<(u64, [f32; 2])> = raw
            .chunks_exact(ESCAPE_BYTES)
            .map(|e| {
                let f32_at = |k: usize| f32::from_le_bytes(e[k..k + 4].try_into().expect("4"));
                (
                    u64::from_le_bytes(e[0..8].try_into().expect("8 bytes")),
                    [f32_at(8), f32_at(12)],
                )
            })
            .collect();
        if escapes.windows(2).any(|w| w[0].0 >= w[1].0)
            || escapes.last().is_some_and(|e| e.0 >= stars)
        {
            return Err(damaged());
        }
        Ok(Self {
            path: path.into(),
            manifest,
            offsets,
            data_start,
            ids_start,
            escapes,
        })
    }

    pub fn manifest(&self) -> &Manifest {
        &self.manifest
    }

    /// The record numbers, first and end, of the cells in zones `lo` up to `hi`: one span, since
    /// cells are stored zone by zone.
    pub(crate) fn zone_span(&self, lo: usize, hi: usize) -> (u64, u64) {
        (
            self.offsets[lo.min(ZONES) * RA_BINS],
            self.offsets[hi.min(ZONES) * RA_BINS],
        )
    }

    /// The records of `span`, decoded, with their identifiers and proper motions.
    pub(crate) fn records(&self, span: (u64, u64)) -> Result<Vec<Record>, CatalogError> {
        let mut f = self.file()?;
        let mut bufs = Buffers::default();
        let mut out = Vec::with_capacity((span.1 - span.0) as usize);
        self.each_record(&mut f, span, &mut bufs, &mut |r| out.push(r))?;
        Ok(out)
    }

    /// Reads every byte after the cell table and checks the manifest's fingerprint, so a damaged
    /// or altered file is found before use. Opening checks only the file's length and layout.
    pub fn verify(&self) -> Result<(), CatalogError> {
        let mut f = BufReader::with_capacity(1 << 20, self.file()?);
        f.seek(SeekFrom::Start(self.data_start))
            .map_err(|source| CatalogError::Io {
                path: self.path.clone(),
                source,
            })?;
        let mut hash = 0xcbf2_9ce4_8422_2325u64;
        let mut buf = vec![0u8; 1 << 20];
        loop {
            let n = f.read(&mut buf).map_err(|source| CatalogError::Io {
                path: self.path.clone(),
                source,
            })?;
            if n == 0 {
                break;
            }
            fnv(&mut hash, &buf[..n]);
        }
        let found = format!("{hash:016x}");
        if found == self.manifest.fingerprint {
            Ok(())
        } else {
            Err(malformed(
                &self.path,
                format!(
                    "fingerprint {found}, the manifest states {}: the file is damaged or was \
                     changed; download or import it again",
                    self.manifest.fingerprint
                ),
            ))
        }
    }

    fn bands(&self) -> [Band; 3] {
        [self.manifest.band, Band::Default, Band::Default]
    }

    fn read_at(
        &self,
        f: &mut File,
        at: u64,
        buf: &mut Vec<u8>,
        len: usize,
    ) -> Result<(), CatalogError> {
        buf.resize(len, 0);
        f.seek(SeekFrom::Start(at))
            .and_then(|_| f.read_exact(buf))
            .map_err(|source| CatalogError::Io {
                path: self.path.clone(),
                source,
            })
    }

    fn escape(&self, number: u64) -> Option<[f32; 2]> {
        self.escapes
            .binary_search_by_key(&number, |e| e.0)
            .ok()
            .map(|k| self.escapes[k].1)
    }

    /// Decode records `lo` up to, but not including, `hi`, and pass each to `visit`.
    fn each_record(
        &self,
        f: &mut File,
        (lo, hi): (u64, u64),
        bufs: &mut Buffers,
        visit: &mut impl FnMut(Record),
    ) -> Result<(), CatalogError> {
        let n = (hi - lo) as usize;
        let size = RECORD_BYTES;
        self.read_at(
            f,
            self.data_start + lo * size as u64,
            &mut bufs.records,
            n * size,
        )?;
        if let Some(at) = self.ids_start {
            self.read_at(f, at + lo * ID_BYTES as u64, &mut bufs.ids, n * ID_BYTES)?;
        }
        for (k, b) in bufs.records.chunks_exact(size).enumerate() {
            let number = lo + k as u64;
            let id = match self.ids_start {
                Some(_) => u64::from_le_bytes(
                    bufs.ids[k * ID_BYTES..(k + 1) * ID_BYTES]
                        .try_into()
                        .expect("8 bytes"),
                ),
                None => number,
            };
            visit(Record::decode(b, id, || self.escape(number)));
        }
        Ok(())
    }

    fn file(&self) -> Result<File, CatalogError> {
        File::open(&self.path).map_err(|source| CatalogError::Io {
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
    fn fingerprint(&self) -> Option<&str> {
        Some(&self.manifest.fingerprint)
    }

    fn reference_epoch(&self) -> Option<f64> {
        Some(self.manifest.epoch)
    }

    /// The catalogue's name and its data release from the manifest, such as `Gaia DR3` and
    /// `DR3`, so that files of one release cut to other depths or split into tiles share an
    /// identity and the pattern indexes built from any of them. A file imported without a release
    /// gives its fingerprint instead, so it pairs only with indexes built from itself.
    fn id(&self) -> CatalogId {
        let release = if self.manifest.release.is_empty() {
            self.manifest.fingerprint.clone()
        } else {
            self.manifest.release.clone()
        };
        CatalogId {
            name: self.manifest.name.clone(),
            release,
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
        let mut f = self.file()?;
        let mut bufs = Buffers::default();
        let mut out = Vec::new();
        for span in self.spans(centre, reach) {
            self.each_record(&mut f, span, &mut bufs, &mut |r| {
                if let Some((star, v)) = shape.star(&r.row(epoch), query) {
                    if within(v, c, radius) {
                        out.push(star);
                    }
                }
            })?;
        }
        Ok(out)
    }

    fn mag_limit(&self) -> Option<f32> {
        self.manifest.mag_limit
    }

    fn scan(&self, query: &StarQuery, visit: &mut dyn FnMut(Star)) -> Result<(), CatalogError> {
        let bands = self.bands();
        let shape = Shape { bands: &bands };
        let epoch = self.manifest.epoch as f32;
        let mut f = self.file()?;
        let total = self.offsets[CELLS];
        let mut bufs = Buffers::default();
        let step = 1 << 16;
        let mut at = 0;
        while at < total {
            let end = (at + step).min(total);
            self.each_record(&mut f, (at, end), &mut bufs, &mut |r| {
                if let Some((star, _)) = shape.star(&r.row(epoch), query) {
                    visit(star);
                }
            })?;
            at = end;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;
