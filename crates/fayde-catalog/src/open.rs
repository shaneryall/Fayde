//! Open any supported catalogue from a path, and describe what is at a path.
//!
//! | Format  | Path                                                   |
//! |---------|--------------------------------------------------------|
//! | UCAC4   | directory holding `u4b/` (or the `z001` … `z900` files) |
//! | Tycho-2 | directory holding `tyc2.dat.00` … `tyc2.dat.19`         |
//! | `.fcat` | file written by `fayde catalog import`                 |
//! | table   | `.csv`, `.tsv`, `.txt` or `.psv` file                  |

use std::path::{Path, PathBuf};

use fayde_core::Portable;

use crate::{
    fcat::{self, FcatCatalog},
    table, tycho2,
    ucac4::{self, Ucac4Catalog},
    Catalog, CatalogError,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    Ucac4,
    Tycho2,
    Fcat,
    /// A folder of `.fcat` tiles with a `catalog-set.json` manifest ([`crate::tiles`]).
    Tiles,
    Table,
}

impl Format {
    pub fn name(self) -> &'static str {
        match self {
            Self::Ucac4 => "UCAC4",
            Self::Tycho2 => "Tycho-2",
            Self::Fcat => "Fayde catalogue file (.fcat)",
            Self::Tiles => "Fayde catalogue in tiles (catalog-set.json)",
            Self::Table => "star table",
        }
    }
}

const TABLE_EXTENSIONS: &[&str] = &["csv", "tsv", "txt", "psv", "tab"];
/// Formats people download that Fayde does not read, with what to do instead.
const OTHER: &[(&str, &str)] = &[
    (
        "fits",
        "Fayde reads star tables as text. Save the table as CSV (for example with Astropy: \
         Table.read('stars.fits').write('stars.csv')), then use the CSV",
    ),
    ("fit", "save the table as CSV, then use the CSV"),
    (
        "vot",
        "save the VOTable as CSV (TOPCAT or Astropy can), then use the CSV",
    ),
    (
        "xml",
        "if this is a VOTable, save it as CSV (TOPCAT or Astropy can), then use the CSV",
    ),
    ("parquet", "save the table as CSV, then use the CSV"),
    ("ecsv", "rename it to .csv: Fayde skips the # header lines"),
    ("gz", "decompress it first (gunzip)"),
    ("bz2", "decompress it first (bunzip2)"),
    ("zip", "unzip it first"),
    (
        "fidx",
        "this is a pattern index, not a catalogue: give it with --index, and give the catalogue \
         it was built from with --catalog",
    ),
];

fn extension(path: &Path) -> String {
    path.extension()
        .map(|e| e.to_string_lossy().to_ascii_lowercase())
        .unwrap_or_default()
}

fn is_ucac4(path: &Path) -> bool {
    path.join("u4b").is_dir()
        || (1..=ucac4::N_ZONES).any(|z| path.join(format!("z{z:03}")).is_file())
}

/// Catalogues directly inside `dir`: subdirectories that are UCAC4 or Tycho-2, `.fcat` files and
/// star tables, sorted by name.
fn catalogues_in(dir: &Path) -> Vec<(PathBuf, Format)> {
    let mut found: Vec<(PathBuf, Format)> = std::fs::read_dir(dir)
        .map(|d| {
            d.filter_map(Result::ok)
                .map(|e| e.path())
                .filter_map(|p| {
                    if p.is_dir() {
                        if is_ucac4(&p) {
                            Some((p, Format::Ucac4))
                        } else if tycho2::Files::find(&p).found() {
                            Some((p, Format::Tycho2))
                        } else {
                            None
                        }
                    } else if extension(&p) == "fcat" {
                        Some((p, Format::Fcat))
                    } else if TABLE_EXTENSIONS.contains(&extension(&p).as_str())
                        && extension(&p) != "txt"
                    {
                        Some((p, Format::Table))
                    } else {
                        None
                    }
                })
                .collect()
        })
        .unwrap_or_default();
    found.sort_by(|a, b| a.0.cmp(&b.0));
    found
}

fn listing(dir: &Path) -> String {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .map(|d| {
            d.filter_map(Result::ok)
                .map(|e| e.file_name().to_string_lossy().into_owned())
                .collect()
        })
        .unwrap_or_default();
    names.sort();
    let n = names.len();
    names.truncate(8);
    match n {
        0 => "it is empty".into(),
        n if n > 8 => format!("it holds {}, … ({n} entries)", names.join(", ")),
        _ => format!("it holds {}", names.join(", ")),
    }
}

/// Work out which catalogue format is at `path`, and the path to open it from.
pub fn detect(path: &Path) -> Result<(Format, PathBuf), CatalogError> {
    let not_found = |why: String| Err(CatalogError::NotFound(why));
    if !path.exists() {
        return not_found(format!("{} does not exist", path.display()));
    }
    if path.is_dir() {
        if crate::tiles::is_tile_set(path) {
            return Ok((Format::Tiles, path.into()));
        }
        if is_ucac4(path) {
            return Ok((Format::Ucac4, path.into()));
        }
        if tycho2::Files::find(path).found() {
            return Ok((Format::Tycho2, path.into()));
        }
        let inside = catalogues_in(path);
        if let [(f, Format::Fcat)] = inside.as_slice() {
            return Ok((Format::Fcat, f.clone()));
        }
        if !inside.is_empty() {
            let names: Vec<String> = inside
                .iter()
                .map(|(p, f)| {
                    let name = p
                        .file_name()
                        .map_or(String::new(), |n| n.to_string_lossy().into());
                    let slash = if p.is_dir() { "/" } else { "" };
                    let what = if *f == Format::Fcat {
                        ".fcat file"
                    } else {
                        f.name()
                    };
                    format!("{name}{slash} ({what})")
                })
                .collect();
            return not_found(format!(
                "{} holds {}: {}. Give the catalogue itself, for example {}",
                path.display(),
                if inside.len() == 1 {
                    "a catalogue"
                } else {
                    "several catalogues"
                },
                names.join(", "),
                inside[0].0.display()
            ));
        }
        return not_found(format!(
            "{} is not a catalogue Fayde knows: {}. Fayde reads a UCAC4 directory (holding \
             u4b/), a Tycho-2 directory (holding tyc2.dat.00 …), an .fcat file, or a CSV star \
             table. See docs/catalog.md",
            path.display(),
            listing(path)
        ));
    }
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().to_ascii_lowercase())
        .unwrap_or_default();
    if name.starts_with("tyc2.dat") || name.starts_with("suppl_1.dat") {
        let dir = path.parent().unwrap_or(Path::new(".")).to_path_buf();
        return Ok((Format::Tycho2, dir));
    }
    if fcat::is_fcat(path) {
        return Ok((Format::Fcat, path.into()));
    }
    let ext = extension(path);
    if TABLE_EXTENSIONS.contains(&ext.as_str()) {
        return Ok((Format::Table, path.into()));
    }
    if let Some((_, what)) = OTHER.iter().find(|(e, _)| *e == ext) {
        return not_found(format!("{}: {what}", path.display()));
    }
    if path.parent().is_some_and(is_ucac4) {
        return Ok((Format::Ucac4, path.parent().expect("checked").into()));
    }
    not_found(format!(
        "{} is not a catalogue Fayde knows. Give a UCAC4 or Tycho-2 directory, an .fcat file, \
         or a CSV star table. See docs/catalog.md",
        path.display()
    ))
}

/// Open the catalogue at `path`, whatever its format.
pub fn open(path: impl AsRef<Path>) -> Result<Box<dyn Catalog + Send + Sync>, CatalogError> {
    let (format, at) = detect(path.as_ref())?;
    Ok(match format {
        Format::Ucac4 => Box::new(Ucac4Catalog::open(at)?),
        Format::Tycho2 => Box::new(tycho2::open(at)?),
        Format::Fcat => Box::new(FcatCatalog::open(at)?),
        Format::Tiles => Box::new(crate::tiles::TileCatalog::open(at)?),
        Format::Table => Box::new(table::open(at, &table::Columns::default())?),
    })
}

/// What `fayde catalog check` reports about a path.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Inspection {
    pub format: Option<Format>,
    /// The catalogue opens and is complete.
    pub ready: bool,
    pub facts: Vec<(String, String)>,
    /// Problems that stop it opening or make it incomplete.
    pub problems: Vec<String>,
    /// Things that work but are worth knowing.
    pub notes: Vec<String>,
    /// Commands or steps that fix the problems.
    pub fixes: Vec<String>,
    /// Smallest field width (degrees) the star density supports, roughly.
    pub min_field_deg: Option<f64>,
}

impl Inspection {
    fn fact(&mut self, k: &str, v: impl Into<String>) {
        self.facts.push((k.into(), v.into()));
    }
}

// The whole sky in square degrees: 4π sr × (180/π)² = 129 600/π.
const SKY_SQ_DEG: f64 = 41_252.96;

/// Field width at which a catalogue with this many stars per square degree gives about 100
/// stars per field: enough for a reliable match.
pub fn min_field_deg(stars: f64, sky_fraction: f64) -> Option<f64> {
    let density = stars / (sky_fraction * SKY_SQ_DEG);
    (density > 0.0 && density.is_finite()).then(|| (100.0 / density).sqrt())
}

fn size_text(bytes: u64) -> String {
    match bytes {
        b if b >= 1_000_000_000 => format!("{:.1} GB", b as f64 / 1e9),
        b if b >= 1_000_000 => format!("{:.0} MB", b as f64 / 1e6),
        b => format!("{} KB", b.div_ceil(1000)),
    }
}

fn ranges(missing: &[u16]) -> Vec<(u16, u16)> {
    let mut out: Vec<(u16, u16)> = Vec::new();
    for &z in missing {
        match out.last_mut() {
            Some(r) if r.1 + 1 == z => r.1 = z,
            _ => out.push((z, z)),
        }
    }
    out
}

const UCAC4_URL: &str = "https://vizier.cfa.harvard.edu/ftp/cats/I/322A/UCAC4";

/// The directory to give `fayde catalog download ucac4`: the one holding `u4b/`.
fn ucac4_root(dir: &Path) -> PathBuf {
    if dir.join("u4b").is_dir() {
        dir.to_path_buf()
    } else {
        dir.parent().unwrap_or(dir).to_path_buf()
    }
}

fn inspect_ucac4(dir: &Path, i: &mut Inspection) {
    let (zones, aux) = if dir.join("u4b").is_dir() {
        (dir.join("u4b"), dir.join("u4i"))
    } else {
        (dir.to_path_buf(), dir.parent().unwrap_or(dir).join("u4i"))
    };
    let mut missing = Vec::new();
    let mut bytes = 0;
    for z in 1..=ucac4::N_ZONES {
        match std::fs::metadata(zones.join(format!("z{z:03}"))) {
            Ok(m) if m.is_file() => bytes += m.len(),
            _ => missing.push(z),
        }
    }
    let present = usize::from(ucac4::N_ZONES) - missing.len();
    i.fact(
        "zone files",
        format!("{present} of 900 ({})", size_text(bytes)),
    );
    if !missing.is_empty() {
        let r = ranges(&missing);
        let text: Vec<String> = r
            .iter()
            .map(|&(a, b)| {
                if a == b {
                    format!("z{a:03}")
                } else {
                    format!("z{a:03}–z{b:03}")
                }
            })
            .collect();
        i.problems.push(format!(
            "{} zone files are missing: {}",
            missing.len(),
            text.join(", ")
        ));
        i.fixes.push(format!(
            "fayde catalog download ucac4 \"{}\"",
            ucac4_root(dir).display()
        ));
        i.fixes
            .push("or download the missing zone files by hand:".into());
        i.fixes.push(format!("cd \"{}\"", zones.display()));
        for (a, b) in r {
            i.fixes.push(if a == b {
                format!("curl -fO \"{UCAC4_URL}/u4b/z{a:03}\"")
            } else {
                format!("curl -fO \"{UCAC4_URL}/u4b/z[{a:03}-{b:03}]\"")
            });
        }
    }
    for (file, without) in [
        (
            "u4index.unf",
            "lookups search each zone file instead of seeking: slower",
        ),
        (
            "u4hpm.dat",
            "about 32,000 fast-moving stars have no proper motion: their positions are less exact",
        ),
    ] {
        if aux.join(file).is_file() {
            i.fact(file, "present");
        } else {
            i.fact(file, "missing");
            i.notes.push(format!(
                "{file} is missing, so {without}. Download it (fayde catalog download ucac4 \"{}\" \
                 fetches it too):",
                ucac4_root(dir).display()
            ));
            i.notes.push(format!(
                "    mkdir -p \"{0}\" && cd \"{0}\" && curl -fO \"{UCAC4_URL}/u4i/{file}\"",
                aux.display()
            ));
        }
    }
    if present > 0 {
        if let Err(e) = Ucac4Catalog::open(dir) {
            i.problems.push(e.to_string());
        }
    }
    i.ready = missing.is_empty() && i.problems.is_empty();
    i.fact("depth", "to magnitude 16 (113 million stars)");
    i.min_field_deg = Some(0.2);
}

fn inspect_tycho2(dir: &Path, i: &mut Inspection) {
    let f = tycho2::Files::find(dir);
    let bytes: u64 = f
        .main
        .iter()
        .filter_map(|p| std::fs::metadata(p).ok())
        .map(|m| m.len())
        .sum();
    let stars = bytes / tycho2::MAIN_LINE_BYTES;
    i.fact(
        "main catalogue",
        format!(
            "{} file(s), about {stars} of {} stars",
            f.main.len(),
            tycho2::MAIN_RECORDS
        ),
    );
    i.fact(
        "supplement 1",
        if f.suppl_1.is_some() {
            "present"
        } else {
            "missing"
        },
    );
    if !f.compressed.is_empty() {
        let names: Vec<String> = f
            .compressed
            .iter()
            .filter_map(|p| p.file_name())
            .map(|n| n.to_string_lossy().into_owned())
            .collect();
        i.problems
            .push(format!("{} file(s) are still compressed", names.len()));
        i.fixes.push(format!("cd \"{}\"", f.dir.display()));
        i.fixes.push(format!("gunzip {}", names.join(" ")));
    }
    if !f.missing_pieces.is_empty() {
        let names: Vec<String> = f
            .missing_pieces
            .iter()
            .map(|k| format!("tyc2.dat.{k:02}"))
            .collect();
        i.problems
            .push(format!("missing pieces: {}", names.join(", ")));
        i.fixes.push(format!(
            "fayde catalog download tycho2 \"{}\"",
            f.dir.display()
        ));
        i.fixes.push("or download them by hand:".into());
        i.fixes.push(format!("cd \"{}\"", f.dir.display()));
        for n in names {
            i.fixes.push(format!(
                "curl -fO \"https://vizier.cfa.harvard.edu/ftp/cats/I/259/{n}.gz\" && gunzip {n}.gz"
            ));
        }
    } else if f.compressed.is_empty() && f.main.len() == 1 && stars < tycho2::MAIN_RECORDS {
        i.notes.push(format!(
            "tyc2.dat holds about {stars} stars of {}: it may be incomplete",
            tycho2::MAIN_RECORDS
        ));
    }
    if f.suppl_1.is_none() && !f.compressed.iter().any(|p| p.ends_with("suppl_1.dat.gz")) {
        i.notes.push(
            "suppl_1.dat is missing: about 17,600 of the brightest stars are left out, which \
             matters for wide fields. Download it into the same directory:"
                .into(),
        );
        i.notes.push(
            "    curl -fO \"https://vizier.cfa.harvard.edu/ftp/cats/I/259/suppl_1.dat.gz\" && gunzip suppl_1.dat.gz".into(),
        );
    }
    if i.problems.is_empty() {
        if let Err(e) = tycho2::open(dir) {
            i.problems.push(e.to_string());
        }
    }
    i.ready = f.complete() && i.problems.is_empty();
    i.fact("depth", "to magnitude 11.5 (2.5 million stars)");
    i.min_field_deg = min_field_deg(tycho2::MAIN_RECORDS as f64, 1.0);
}

fn inspect_fcat(path: &Path, i: &mut Inspection) {
    match FcatCatalog::open(path) {
        Ok(c) => {
            let m = c.manifest();
            i.fact("name", m.name.clone());
            if !m.release.is_empty() {
                i.fact("release", m.release.clone());
            }
            i.fact("stars", m.stars.to_string());
            i.fact("magnitude", fcat::band_name(m.band));
            if let Some([a, b]) = m.mag_range {
                i.fact("magnitudes", format!("{a:.1} to {b:.1}"));
            }
            if let Some(l) = m.mag_limit {
                i.fact("magnitude limit", format!("{l}"));
            }
            i.fact("epoch", format!("{}", m.epoch));
            i.fact("sky covered", format!("{:.1}%", 100.0 * m.sky_fraction));
            i.fact("imported from", m.source.clone());
            i.fact("columns", m.columns.clone());
            i.fact(
                "identifiers",
                if m.ids_stored {
                    "stored"
                } else {
                    "not stored: stars are numbered by their place in the file"
                },
            );
            if !m.credit.is_empty() {
                i.fact("credit", m.credit.clone());
            }
            if !m.license.is_empty() {
                i.fact("license", m.license.clone());
            }
            if m.sky_fraction < 0.98 {
                i.notes.push(format!(
                    "This catalogue covers {:.1}% of the sky: images outside it cannot be solved.",
                    100.0 * m.sky_fraction
                ));
            }
            i.min_field_deg = min_field_deg(m.stars as f64, m.sky_fraction.max(1e-6));
            i.ready = m.stars > 0;
            if m.stars == 0 {
                i.problems.push("the catalogue holds no stars".into());
            }
        }
        Err(e) => i.problems.push(e.to_string()),
    }
}

/// The declinations, in degrees, that the bands of a tile set hold, as runs of adjacent bands.
fn held_runs(m: &crate::tiles::TileManifest) -> Vec<(f64, f64)> {
    let mut runs: Vec<(f64, f64)> = Vec::new();
    let mut held: Vec<u32> = m
        .tiles
        .iter()
        .map(|t| t.band)
        .chain(m.empty.iter().copied())
        .collect();
    held.sort_unstable();
    for band in held {
        let (lo, hi) = m.band_range(band);
        match runs.last_mut() {
            Some(run) if (run.1 - lo).abs() < 1e-9 => run.1 = hi,
            _ => runs.push((lo, hi)),
        }
    }
    runs
}

fn inspect_tiles(path: &Path, i: &mut Inspection) {
    let c = match crate::tiles::TileCatalog::open(path) {
        Ok(c) => c,
        Err(e) => {
            i.problems.push(e.to_string());
            return;
        }
    };
    if let Err(e) = c.check() {
        i.problems.push(e.to_string());
        return;
    }
    let m = c.manifest();
    i.fact("name", m.name.clone());
    if !m.release.is_empty() {
        i.fact("release", m.release.clone());
    }
    let stars: u64 = m.tiles.iter().map(|t| t.stars).sum();
    i.fact("stars", stars.to_string());
    if let Some(l) = m.mag_limit {
        i.fact("magnitude limit", format!("{l}"));
    }
    i.fact("epoch", format!("{}", m.epoch));
    i.fact(
        "tiles",
        format!(
            "{} of {} bands of {}° in declination",
            m.tiles.len() + m.empty.len(),
            m.bands(),
            m.band_deg
        ),
    );
    let sky: f64 = held_runs(m)
        .iter()
        .map(|(lo, hi)| (hi.to_radians().psin() - lo.to_radians().psin()) / 2.0)
        .sum();
    i.fact("sky covered", format!("{:.1}%", 100.0 * sky));
    if !m.credit.is_empty() {
        i.fact("credit", m.credit.clone());
    }
    if !m.license.is_empty() {
        i.fact("license", m.license.clone());
    }
    if ((m.tiles.len() + m.empty.len()) as u32) < m.bands() {
        let runs: Vec<String> = held_runs(m)
            .iter()
            .map(|(lo, hi)| format!("{lo}° to {hi}°"))
            .collect();
        i.notes.push(format!(
            "These tiles hold declinations {}: images elsewhere need the other bands, which \
             fayde data download --around RA,DEC,RADIUS fetches.",
            runs.join(", ")
        ));
    }
    i.min_field_deg = min_field_deg(stars as f64, sky.max(1e-6));
    i.ready = stars > 0;
    if stars == 0 {
        i.problems.push("the tile set holds no stars".into());
    }
}

fn inspect_table(path: &Path, i: &mut Inspection) {
    let mut n = 0u64;
    let mut cells = std::collections::HashSet::new();
    let mut mags = 0u64;
    let result = table::read(path, &table::Columns::default(), &mut |r| {
        n += 1;
        mags += u64::from(r.mags[0].is_finite());
        cells.insert((
            (r.dec_deg + 90.0).floor() as i32,
            r.ra_deg.rem_euclid(360.0).floor() as i32,
        ));
    });
    let (layout, summary) = match result {
        Ok(v) => v,
        Err(e) => {
            i.problems.push(e.to_string());
            i.fixes.push(format!(
                "fayde catalog import \"{}\" --ra <column> --dec <column> --mag <column> -o stars.fcat",
                path.display()
            ));
            return;
        }
    };
    let col = |k: Option<usize>| k.map_or("none".to_string(), |k| layout.name(k).to_string());
    i.fact(
        "rows",
        format!("{} ({} skipped)", summary.rows, summary.skipped),
    );
    i.fact(
        "RA, Dec columns",
        format!("{}, {}", layout.name(layout.ra), layout.name(layout.dec)),
    );
    i.fact(
        "magnitude column",
        format!("{} ({})", col(layout.mag), fcat::band_name(layout.band)),
    );
    i.fact(
        "proper motion",
        layout.pm.map_or("none".into(), |[a, b]| {
            format!("{}, {}", layout.name(a), layout.name(b))
        }),
    );
    i.fact(
        "epoch",
        match layout.epoch_column {
            Some(k) => format!("from column {}", layout.name(k)),
            None => format!("{} ({})", layout.epoch, layout.epoch_note),
        },
    );
    let area: f64 = cells
        .iter()
        .map(|&(d, _)| {
            let lo = (f64::from(d) - 90.0).to_radians().psin();
            let hi = (f64::from(d) - 89.0).to_radians().psin();
            1f64.to_radians() * (hi - lo)
        })
        .sum::<f64>()
        / (4.0 * std::f64::consts::PI);
    i.fact("sky covered", format!("about {:.1}%", 100.0 * area));
    if n == 0 {
        i.problems.push("no rows with a readable position".into());
        return;
    }
    if layout.mag.is_none() || mags == 0 {
        i.problems.push(
            "no magnitudes: Fayde needs them to pick the brightest stars. Name the column with \
             --mag when importing"
                .into(),
        );
        i.fixes.push(format!(
            "fayde catalog import \"{}\" --mag <column> -o stars.fcat",
            path.display()
        ));
    }
    if layout.epoch_column.is_none() && layout.epoch_note.starts_with("assumed") {
        i.notes.push(format!(
            "Epoch {}: {}. To set it, import with --epoch <year>.",
            layout.epoch, layout.epoch_note
        ));
    }
    if layout.pm.is_none() {
        i.notes.push(
            "No proper motions: stars are placed where they were at the table's epoch.".into(),
        );
    }
    if area < 0.98 {
        i.notes.push(format!(
            "This table covers about {:.1}% of the sky: images outside it cannot be solved.",
            100.0 * area
        ));
    }
    if n > 1_000_000 {
        i.notes.push(format!(
            "{n} rows are read at every run. Import the table once for faster runs:"
        ));
        i.notes.push(format!(
            "    fayde catalog import \"{}\" -o {}.fcat",
            path.display(),
            path.file_stem()
                .map_or("stars".into(), |s| s.to_string_lossy().into_owned())
        ));
    }
    i.min_field_deg = min_field_deg(n as f64, area.max(1e-6));
    i.ready = i.problems.is_empty();
}

/// Describe the catalogue at `path`: what it is, whether it is complete, and how to fix it.
pub fn inspect(path: &Path) -> Inspection {
    let mut i = Inspection::default();
    let (format, at) = match detect(path) {
        Ok(v) => v,
        Err(e) => {
            i.problems.push(match e {
                CatalogError::NotFound(why) => why,
                e => e.to_string(),
            });
            return i;
        }
    };
    i.format = Some(format);
    i.fact("format", format.name());
    i.fact("path", at.display().to_string());
    match format {
        Format::Ucac4 => inspect_ucac4(&at, &mut i),
        Format::Tycho2 => inspect_tycho2(&at, &mut i),
        Format::Fcat => inspect_fcat(&at, &mut i),
        Format::Tiles => inspect_tiles(&at, &mut i),
        Format::Table => inspect_table(&at, &mut i),
    }
    i
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp(tag: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("fayde-open-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn detects_each_format() {
        let ucac = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/ucac4");
        if ucac.join("u4b").is_dir() {
            assert_eq!(detect(&ucac).unwrap().0, Format::Ucac4);
            assert_eq!(detect(&ucac.join("u4b")).unwrap().0, Format::Ucac4);
        }
        let d = temp("detect");
        std::fs::write(d.join("tyc2.dat"), "").unwrap();
        assert_eq!(detect(&d).unwrap(), (Format::Tycho2, d.clone()));
        assert_eq!(
            detect(&d.join("tyc2.dat")).unwrap(),
            (Format::Tycho2, d.clone())
        );
        let csv = d.join("gaia.csv");
        std::fs::write(&csv, "ra,dec,phot_g_mean_mag\n10,20,12\n").unwrap();
        assert_eq!(detect(&csv).unwrap().0, Format::Table);
        let e = detect(&d.join("x.fits")).unwrap_err().to_string();
        assert!(e.contains("does not exist"), "{e}");
        std::fs::write(d.join("x.fits"), "").unwrap();
        let e = detect(&d.join("x.fits")).unwrap_err().to_string();
        assert!(e.contains("CSV"), "{e}");
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn unknown_directory_says_what_it_holds() {
        let d = temp("unknown");
        std::fs::write(d.join("notes.md"), "").unwrap();
        let e = detect(&d).unwrap_err().to_string();
        assert!(
            e.contains("notes.md") && e.contains("docs/catalog.md"),
            "{e}"
        );
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn a_folder_of_catalogues_names_them_instead_of_picking_one() {
        let d = temp("several");
        std::fs::create_dir_all(d.join("Tycho2")).unwrap();
        std::fs::write(d.join("Tycho2/tyc2.dat"), "x\n").unwrap();
        std::fs::write(d.join("gaia.csv"), "ra,dec,mag\n1,2,3\n").unwrap();
        std::fs::write(d.join("notes.txt"), "not a table\n").unwrap();
        let e = detect(&d).unwrap_err().to_string();
        assert!(e.contains("several catalogues"), "{e}");
        assert!(
            e.contains("Tycho2/ (Tycho-2)") && e.contains("gaia.csv (star table)"),
            "{e}"
        );
        assert!(!e.contains("notes.txt"), "{e}");
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn inspects_an_incomplete_ucac4_with_download_commands() {
        let d = temp("ucac4");
        std::fs::create_dir_all(d.join("u4b")).unwrap();
        for z in 1..=10u16 {
            std::fs::write(d.join(format!("u4b/z{z:03}")), "").unwrap();
        }
        std::fs::write(d.join("u4b/z012"), "").unwrap();
        let i = inspect(&d);
        assert_eq!(i.format, Some(Format::Ucac4));
        assert!(!i.ready);
        assert!(
            i.problems[0].contains("889 zone files are missing: z011, z013–z900"),
            "{:?}",
            i.problems
        );
        assert!(
            i.fixes.iter().any(|f| f.ends_with("u4b/z[013-900]\"")),
            "{:?}",
            i.fixes
        );
        assert!(i.notes.iter().any(|n| n.contains("u4index.unf")));
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn inspects_a_table() {
        let d = temp("table");
        let csv = d.join("stars.csv");
        std::fs::write(
            &csv,
            "source_id,ra,dec,phot_g_mean_mag\n1,10,20,12\n2,10.1,20,13\n",
        )
        .unwrap();
        let i = inspect(&csv);
        assert!(i.ready, "{:?}", i.problems);
        assert!(i
            .facts
            .iter()
            .any(|(k, v)| k == "epoch" && v.starts_with("2016")));
        assert!(i.notes.iter().any(|n| n.contains("of the sky")));
        let cat = open(&csv).unwrap();
        assert_eq!(cat.id().name, "stars");
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn density_rule_of_thumb() {
        let ucac4 = min_field_deg(113e6, 1.0).unwrap();
        let tycho = min_field_deg(2.5e6, 1.0).unwrap();
        assert!((0.15..0.25).contains(&ucac4), "{ucac4}");
        assert!((1.0..1.6).contains(&tycho), "{tycho}");
    }
}
