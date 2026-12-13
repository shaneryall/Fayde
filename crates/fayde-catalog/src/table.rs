//! Plain-text star tables: CSV, TSV, semicolon- or bar-separated, as written by the Gaia
//! archive, VizieR, astroquery/Astropy, TOPCAT or a spreadsheet.
//!
//! The first non-comment line names the columns. Columns are found by their usual names
//! (`ra`, `RA_ICRS`, `RAJ2000`, `phot_g_mean_mag`, `Vmag`, …) or named explicitly with
//! [`Columns`]. Rows whose position does not parse, such as VizieR's unit and dash lines, are
//! skipped and counted.

use std::{
    io::{BufRead, BufReader},
    path::Path,
};

use fayde_core::Portable;

use crate::{
    dense::{DenseCatalog, Row},
    Band, CatalogError, CatalogId,
};

/// Column names given by the user; any left out are found automatically.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Columns {
    pub ra: Option<String>,
    pub dec: Option<String>,
    pub mag: Option<String>,
    pub pmra: Option<String>,
    pub pmdec: Option<String>,
    pub id: Option<String>,
    /// Julian year of the positions, when the table has no epoch column.
    pub epoch: Option<f64>,
}

const RA: &[&str] = &[
    "ra", "ra_icrs", "raj2000", "_raj2000", "ra_deg", "radeg", "ramdeg", "ra_j2000", "alpha",
];
const DEC: &[&str] = &[
    "dec",
    "de",
    "de_icrs",
    "dej2000",
    "_dej2000",
    "dec_deg",
    "decdeg",
    "dedeg",
    "demdeg",
    "dec_j2000",
    "decl",
    "delta",
];
const PMRA: &[&str] = &["pmra", "pm_ra", "pmracosdec", "pmra_cosdec", "pmrac"];
const PMDEC: &[&str] = &["pmdec", "pmde", "pm_dec"];
const RA_ERR: &[&str] = &["ra_error", "e_ra_icrs", "e_raj2000", "e_ra", "ra_err"];
const DEC_ERR: &[&str] = &[
    "dec_error",
    "e_de_icrs",
    "e_dej2000",
    "e_de",
    "e_dec",
    "dec_err",
];
const PMRA_ERR: &[&str] = &["pmra_error", "e_pmra", "pmra_err"];
const PMDEC_ERR: &[&str] = &["pmdec_error", "e_pmde", "e_pmdec", "pmdec_err"];
const EPOCH: &[&str] = &["ref_epoch", "epoch"];
const ID: &[&str] = &[
    "source_id",
    "id",
    "objid",
    "obj_id",
    "hip",
    "tyc",
    "seq",
    "recno",
];
/// Magnitude columns in order of preference, with the band each one is.
const MAGS: &[(&str, Band)] = &[
    ("phot_g_mean_mag", Band::GaiaG),
    ("gmag", Band::GaiaG),
    ("vtmag", Band::TychoVT),
    ("vmag", Band::ApassV),
    ("v", Band::ApassV),
    ("mag", Band::Table),
    ("rmag", Band::ApassR),
    ("r", Band::ApassR),
    ("phot_rp_mean_mag", Band::GaiaRP),
    ("rpmag", Band::GaiaRP),
    ("btmag", Band::TychoBT),
    ("bmag", Band::ApassB),
    ("phot_bp_mean_mag", Band::GaiaBP),
    ("bpmag", Band::GaiaBP),
    ("f.mag", Band::Table),
];

/// What a table's header resolved to.
#[derive(Debug, Clone, PartialEq)]
pub struct Layout {
    pub delimiter: char,
    pub names: Vec<String>,
    pub ra: usize,
    pub dec: usize,
    pub mag: Option<usize>,
    pub band: Band,
    pub pm: Option<[usize; 2]>,
    pub pos_err: Option<[usize; 2]>,
    pub pm_err: Option<[usize; 2]>,
    pub id: Option<usize>,
    pub epoch_column: Option<usize>,
    /// The epoch used when there is no epoch column, and why.
    pub epoch: f64,
    pub epoch_note: &'static str,
}

impl Layout {
    pub fn name(&self, k: usize) -> &str {
        &self.names[k]
    }

    pub fn looks_like_gaia(&self) -> bool {
        self.names
            .iter()
            .any(|n| matches!(norm(n).as_str(), "source_id" | "phot_g_mean_mag"))
    }
}

fn norm(s: &str) -> String {
    s.trim()
        .trim_matches('"')
        .to_ascii_lowercase()
        .replace([' ', '*'], "")
}

fn split(line: &str, delimiter: char) -> Option<Vec<&str>> {
    if delimiter == ' ' {
        return Some(line.split_whitespace().collect());
    }
    if !line.contains('"') {
        return Some(line.split(delimiter).map(str::trim).collect());
    }
    let mut quoted = false;
    let fields = line.split(|c| {
        if c == '"' {
            quoted = !quoted;
        }
        !quoted && c == delimiter
    });
    let mut out = Vec::new();
    for field in fields {
        let value = field.trim();
        if let Some(s) = value.strip_prefix('"') {
            let inner = s.strip_suffix('"')?;
            if inner.split("\"\"").any(|part| part.contains('"')) {
                return None;
            }
            out.push(inner.trim());
        } else if value.contains('"') {
            return None;
        } else {
            out.push(value);
        }
    }
    Some(out)
}

fn detect_delimiter(header: &str) -> char {
    let mut quoted = false;
    header
        .chars()
        .find(|&c| {
            if c == '"' {
                quoted = !quoted;
            }
            !quoted && matches!(c, ',' | '\t' | ';' | '|')
        })
        .unwrap_or(' ')
}

/// Resolve the header line against the user's column names.
pub fn layout(header: &str, user: &Columns) -> Result<Layout, String> {
    let delimiter = detect_delimiter(header);
    let names: Vec<String> = split(header, delimiter)
        .ok_or("invalid quoted column name")?
        .into_iter()
        .map(|n| n.trim_start_matches('#').trim().replace("\"\"", "\""))
        .collect();
    let normed: Vec<String> = names.iter().map(|n| norm(n)).collect();
    let find = |list: &[&str]| list.iter().find_map(|w| normed.iter().position(|n| n == w));
    let given = |what: &str, name: &Option<String>| -> Result<Option<usize>, String> {
        match name {
            None => Ok(None),
            Some(n) => normed
                .iter()
                .position(|c| *c == norm(n))
                .map(Some)
                .ok_or_else(|| {
                    format!(
                        "no {what} column named '{n}'; the columns are: {}",
                        names.join(", ")
                    )
                }),
        }
    };
    let missing = |what: &str, flag: &str| {
        format!(
            "cannot tell which column is {what}; name it with {flag} <column>. The columns are: {}",
            names.join(", ")
        )
    };
    let ra = given("RA", &user.ra)?
        .or_else(|| find(RA))
        .ok_or_else(|| missing("right ascension", "--ra"))?;
    let dec = given("Dec", &user.dec)?
        .or_else(|| find(DEC))
        .ok_or_else(|| missing("declination", "--dec"))?;
    let (mag, band) = match given("magnitude", &user.mag)? {
        Some(k) => (
            Some(k),
            MAGS.iter()
                .find(|(n, _)| *n == normed[k])
                .map_or(Band::Table, |m| m.1),
        ),
        None => MAGS
            .iter()
            .find_map(|(n, b)| normed.iter().position(|c| c == n).map(|k| (Some(k), *b)))
            .unwrap_or((None, Band::Table)),
    };
    let pair = |a: Option<usize>, b: Option<usize>| a.zip(b).map(|(a, b)| [a, b]);
    let pm = pair(
        given("pmRA", &user.pmra)?.or_else(|| find(PMRA)),
        given("pmDec", &user.pmdec)?.or_else(|| find(PMDEC)),
    );
    let id = given("id", &user.id)?.or_else(|| find(ID));
    let epoch_column = if user.epoch.is_some() {
        None
    } else {
        find(EPOCH)
    };
    let mut l = Layout {
        delimiter,
        names: names.clone(),
        ra,
        dec,
        mag,
        band,
        pm,
        pos_err: pair(find(RA_ERR), find(DEC_ERR)),
        pm_err: pair(find(PMRA_ERR), find(PMDEC_ERR)),
        id,
        epoch_column,
        epoch: 2000.0,
        epoch_note: "assumed J2000; give the table's epoch if it is another",
    };
    if let Some(e) = user.epoch {
        (l.epoch, l.epoch_note) = (e, "given");
    } else if epoch_column.is_some() {
        l.epoch_note = "from the epoch column";
    } else if l.looks_like_gaia() {
        (l.epoch, l.epoch_note) = (
            2016.0,
            "assumed 2016.0 (Gaia DR3); give 2015.5 for Gaia DR2",
        );
    }
    Ok(l)
}

/// Parse an angle in degrees, or sexagesimal (`hh:mm:ss` or `hh mm ss`; hours for RA).
fn angle(s: &str, hours: bool) -> Option<f64> {
    if let Ok(v) = s.parse::<f64>() {
        return v.is_finite().then_some(v);
    }
    let parts: Vec<&str> = s.split([':', ' ']).filter(|p| !p.is_empty()).collect();
    if !(2..=3).contains(&parts.len()) {
        return None;
    }
    let neg = parts[0].starts_with('-');
    let mut v = 0.0;
    for (k, p) in parts.iter().enumerate() {
        v += p.trim_start_matches(['-', '+']).parse::<f64>().ok()? / 60f64.ppowi(k as i32);
    }
    let v = if neg { -v } else { v };
    Some(if hours { 15.0 * v } else { v })
}

fn num(fields: &[&str], k: Option<usize>) -> f32 {
    k.and_then(|k| fields.get(k))
        .and_then(|f| f.parse::<f32>().ok())
        .filter(|v| v.is_finite())
        .unwrap_or(f32::NAN)
}

impl Layout {
    /// One data line as a row, or None when its position does not parse.
    pub fn row(&self, line: &str, line_number: u64) -> Option<Row> {
        let f = split(line, self.delimiter)?;
        if f.len() > self.names.len() {
            return None;
        }
        let ra = angle(f.get(self.ra)?, true)?;
        let dec = angle(f.get(self.dec)?, false)?;
        if !(-90.0..=90.0).contains(&dec) {
            return None;
        }
        let epoch = self
            .epoch_column
            .and_then(|k| f.get(k)?.parse::<f64>().ok())
            .filter(|e| (1800.0..=2200.0).contains(e))
            .unwrap_or(self.epoch) as f32;
        let id = self
            .id
            .and_then(|k| f.get(k)?.parse::<u64>().ok())
            .unwrap_or(line_number);
        let two = |p: Option<[usize; 2]>| [num(&f, p.map(|p| p[0])), num(&f, p.map(|p| p[1]))];
        Some(Row {
            id,
            ra_deg: ra,
            dec_deg: dec,
            epoch,
            pm_mas_yr: two(self.pm),
            pos_err_mas: two(self.pos_err),
            central_epoch: [epoch; 2],
            pm_err_mas_yr: two(self.pm_err),
            mags: [num(&f, self.mag), f32::NAN, f32::NAN],
        })
    }
}

/// Counts from reading a table.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Summary {
    pub rows: u64,
    pub skipped: u64,
}

/// Stream a table's rows to `visit`.
pub fn read(
    path: &Path,
    user: &Columns,
    visit: &mut dyn FnMut(Row),
) -> Result<(Layout, Summary), CatalogError> {
    read_table(path, user, visit, None)
}

fn table_lines(
    file: std::fs::File,
    mut fingerprint: Option<&mut u64>,
) -> impl Iterator<Item = std::io::Result<String>> + '_ {
    BufReader::with_capacity(1 << 20, file)
        .lines()
        .inspect(move |line| {
            if let (Some(hash), Ok(s)) = (fingerprint.as_deref_mut(), line) {
                crate::fcat::fnv(hash, s.as_bytes());
                crate::fcat::fnv(hash, b"\n");
            }
        })
}

fn read_table(
    path: &Path,
    user: &Columns,
    visit: &mut dyn FnMut(Row),
    fingerprint: Option<&mut u64>,
) -> Result<(Layout, Summary), CatalogError> {
    let io = |source| CatalogError::Io {
        path: path.into(),
        source,
    };
    let file = std::fs::File::open(path).map_err(io)?;
    let mut lines = table_lines(file, fingerprint);
    let mut n = 0u64;
    let mut next_record = || -> Result<Option<(u64, String)>, CatalogError> {
        while let Some(line) = lines.next() {
            let mut line = line.map_err(io)?;
            n += 1;
            if line.trim().is_empty() || line.trim_start().starts_with('#') {
                continue;
            }
            let start = n;
            let mut quoted = line.matches('"').count() % 2 == 1;
            while quoted {
                if line.len() > 1 << 20 {
                    return Err(CatalogError::Malformed {
                        path: path.into(),
                        reason: format!("quoted record on line {start} exceeds 1 MiB"),
                    });
                }
                let more = lines
                    .next()
                    .ok_or_else(|| CatalogError::Malformed {
                        path: path.into(),
                        reason: format!("unclosed quoted field on line {start}"),
                    })?
                    .map_err(io)?;
                n += 1;
                quoted ^= more.matches('"').count() % 2 == 1;
                line.push('\n');
                line.push_str(&more);
            }
            return Ok(Some((start, line)));
        }
        Ok(None)
    };
    let (_, header) = next_record()?.ok_or_else(|| CatalogError::Malformed {
        path: path.into(),
        reason: "no header line naming the columns".into(),
    })?;
    let layout = layout(&header, user).map_err(|reason| CatalogError::Malformed {
        path: path.into(),
        reason,
    })?;
    let mut s = Summary::default();
    while let Some((line_number, line)) = next_record()? {
        match layout.row(&line, line_number) {
            Some(r) => {
                s.rows += 1;
                visit(r);
            }
            None => s.skipped += 1,
        }
    }
    Ok((layout, s))
}

pub fn catalog_id(path: &Path) -> CatalogId {
    let mut hash = TABLE_HASH_START;
    let result = std::fs::File::open(path)
        .and_then(|file| table_lines(file, Some(&mut hash)).try_for_each(|line| line.map(|_| ())));
    table_id(path, result.ok().map(|_| hash))
}

// FNV-1a over the text with line endings normalized to LF.
const TABLE_HASH_START: u64 = 0xcbf2_9ce4_8422_2325;

fn table_id(path: &Path, hash: Option<u64>) -> CatalogId {
    CatalogId {
        name: path
            .file_stem()
            .map_or("table".into(), |s| s.to_string_lossy().into_owned()),
        release: hash.map_or_else(|| "table".into(), |h| format!("table-{h:016x}")),
        location: path.display().to_string(),
    }
}

/// Read a whole table into memory.
pub fn open(path: impl AsRef<Path>, user: &Columns) -> Result<DenseCatalog, CatalogError> {
    let path = path.as_ref();
    let mut rows = Vec::new();
    let mut hash = TABLE_HASH_START;
    let (layout, summary) = read_table(path, user, &mut |r| rows.push(r), Some(&mut hash))?;
    if summary.rows == 0 {
        return Err(CatalogError::Malformed {
            path: path.into(),
            reason: format!(
                "no rows with a readable position in columns {} and {}",
                layout.name(layout.ra),
                layout.name(layout.dec)
            ),
        });
    }
    Ok(DenseCatalog::new(
        table_id(path, Some(hash)),
        [layout.band, Band::Default, Band::Default],
        rows,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Catalog;

    #[test]
    fn quoted_fields_and_empty_columns_keep_their_places() {
        let p = std::env::temp_dir().join(format!("columns-{}.csv", std::process::id()));
        std::fs::write(
            &p,
            "\"name;type\",ra,dec,mag\n\"pair, 13\",42,17,8\n\"line\n#two, \"\"A\"\"\",43,18,9\n",
        )
        .unwrap();
        let cat = open(&p, &Columns::default()).unwrap();
        assert_eq!(cat.id(), catalog_id(&p));
        assert_eq!(cat.len(), 2);
        let r = cat.rows()[0];
        assert_eq!((r.ra_deg, r.dec_deg, r.mags[0]), (42., 17., 8.));
        assert_eq!((cat.rows()[1].id, cat.rows()[1].ra_deg), (3, 43.));
        std::fs::write(&p, "label\tra\tdec\tmag\n\t42\t17\t8\n").unwrap();
        let tsv = open(&p, &Columns::default()).unwrap();
        assert_ne!(cat.id(), tsv.id());
        let r = tsv.rows()[0];
        assert_eq!((r.ra_deg, r.dec_deg, r.mags[0]), (42., 17., 8.));
        std::fs::write(&p, "label,ra,dec\n\"pair,42,17\n").unwrap();
        assert!(open(&p, &Columns::default()).is_err());
        std::fs::remove_file(p).unwrap();
    }

    #[test]
    fn finds_gaia_archive_columns() {
        let l = layout(
            "source_id,ra,ra_error,dec,dec_error,pmra,pmra_error,pmdec,pmdec_error,phot_g_mean_mag",
            &Columns::default(),
        )
        .unwrap();
        assert_eq!((l.ra, l.dec, l.mag, l.band), (1, 3, Some(9), Band::GaiaG));
        assert_eq!(
            (l.pm, l.pos_err, l.pm_err),
            (Some([5, 7]), Some([2, 4]), Some([6, 8]))
        );
        assert_eq!((l.id, l.epoch), (Some(0), 2016.0));
        let r = l
            .row("4295806720,44.996,0.02,0.005,0.03,1.5,0.1,-2.5,0.1,17.6", 2)
            .unwrap();
        assert_eq!(
            (r.id, r.ra_deg, r.pm_mas_yr, r.mags[0]),
            (4295806720, 44.996, [1.5, -2.5], 17.6)
        );
    }

    #[test]
    fn finds_vizier_tsv_columns_and_skips_unit_lines() {
        let dir = std::env::temp_dir().join(format!("fayde-table-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("viz.tsv");
        std::fs::write(
            &p,
            "#RESOURCE=yCat_1259\n#Column\tRAmdeg\n\nRAmdeg\tDEmdeg\tVTmag\n\"deg\"\t\"deg\"\t\"mag\"\n------\t------\t-----\n10.5\t-20.25\t9.1\n11.0\t-20.0\t\n",
        )
        .unwrap();
        let mut rows = Vec::new();
        let (l, s) = read(&p, &Columns::default(), &mut |r| rows.push(r)).unwrap();
        assert_eq!(
            (l.delimiter, l.band, l.epoch),
            ('\t', Band::TychoVT, 2000.0)
        );
        assert_eq!((s.rows, s.skipped), (2, 2));
        assert_eq!(rows[0].mags[0], 9.1);
        assert!(rows[1].mags[0].is_nan());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn sexagesimal_positions() {
        let l = layout("RAJ2000;DEJ2000;Vmag", &Columns::default()).unwrap();
        let r = l.row("01 30 00.0;-10 30 00;8.5", 2).unwrap();
        assert!((r.ra_deg - 22.5).abs() < 1e-9 && (r.dec_deg + 10.5).abs() < 1e-9);
    }

    #[test]
    fn named_columns_and_helpful_errors() {
        let user = Columns {
            ra: Some("x_ra".into()),
            dec: Some("x_dec".into()),
            mag: Some("brightness".into()),
            epoch: Some(2024.0),
            ..Columns::default()
        };
        let l = layout("x_ra,x_dec,brightness", &user).unwrap();
        assert_eq!((l.mag, l.band, l.epoch), (Some(2), Band::Table, 2024.0));
        let e = layout("lon,lat", &Columns::default()).unwrap_err();
        assert!(e.contains("--ra") && e.contains("lon, lat"), "{e}");
        let e = layout(
            "ra,dec",
            &Columns {
                mag: Some("g".into()),
                ..Columns::default()
            },
        )
        .unwrap_err();
        assert!(e.contains("no magnitude column named 'g'"), "{e}");
    }
}
