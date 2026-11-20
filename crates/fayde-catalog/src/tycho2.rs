//! Tycho-2 (Høg et al. 2000, CDS catalogue I/259) from its original text files.
//!
//! The catalogue directory holds `tyc2.dat.00` … `tyc2.dat.19` (or one joined `tyc2.dat`) and,
//! optionally, `suppl_1.dat`, which adds bright Hipparcos and Tycho-1 stars that the main
//! catalogue lacks. The whole catalogue (about 2.5 million stars) is read into memory.

use std::{
    io::{BufRead, BufReader},
    path::{Path, PathBuf},
};

use crate::{
    dense::{DenseCatalog, Row},
    Band, CatalogError, CatalogId,
};

pub const MAIN_PIECES: usize = 20;
pub const MAIN_RECORDS: u64 = 2_539_913;
pub const SUPPL_1_RECORDS: u64 = 17_588;
/// Bytes per line of the main catalogue (206 characters and a newline).
pub const MAIN_LINE_BYTES: u64 = 207;
pub const SUPPL_LINE_BYTES: u64 = 123;

/// The Tycho-2 files found in a directory.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Files {
    pub dir: PathBuf,
    /// Readable main-catalogue files, in order.
    pub main: Vec<PathBuf>,
    /// Pieces `tyc2.dat.NN` missing (neither plain nor compressed), when the split form is used.
    pub missing_pieces: Vec<usize>,
    /// Files still compressed, which must be decompressed first.
    pub compressed: Vec<PathBuf>,
    pub suppl_1: Option<PathBuf>,
}

impl Files {
    pub fn find(path: &Path) -> Self {
        let dir = if path.is_file() {
            path.parent().unwrap_or(Path::new(".")).to_path_buf()
        } else {
            path.to_path_buf()
        };
        let mut files = Files {
            dir: dir.clone(),
            ..Files::default()
        };
        let gz = |p: &Path| {
            let mut s = p.as_os_str().to_owned();
            s.push(".gz");
            PathBuf::from(s)
        };
        let joined = dir.join("tyc2.dat");
        if joined.is_file() {
            files.main.push(joined);
        } else {
            let any_split = (0..MAIN_PIECES).any(|k| {
                let p = dir.join(format!("tyc2.dat.{k:02}"));
                p.is_file() || gz(&p).is_file()
            });
            if any_split {
                for k in 0..MAIN_PIECES {
                    let p = dir.join(format!("tyc2.dat.{k:02}"));
                    if p.is_file() {
                        files.main.push(p);
                    } else if gz(&p).is_file() {
                        files.compressed.push(gz(&p));
                    } else {
                        files.missing_pieces.push(k);
                    }
                }
            } else if gz(&joined).is_file() {
                files.compressed.push(gz(&joined));
            }
        }
        let suppl = dir.join("suppl_1.dat");
        if suppl.is_file() {
            files.suppl_1 = Some(suppl);
        } else if gz(&suppl).is_file() {
            files.compressed.push(gz(&suppl));
        }
        files
    }

    /// Whether the directory looks like Tycho-2 at all.
    pub fn found(&self) -> bool {
        !self.main.is_empty() || !self.compressed.is_empty()
    }

    pub fn complete(&self) -> bool {
        !self.main.is_empty() && self.missing_pieces.is_empty() && self.compressed.is_empty()
    }
}

fn field(fields: &[&str], k: usize) -> Option<f64> {
    fields.get(k).and_then(|f| f.trim().parse().ok())
}

fn nan(v: Option<f64>) -> f32 {
    v.map_or(f32::NAN, |v| v as f32)
}

fn tyc_id(s: &str) -> Option<u64> {
    let mut it = s.split_whitespace().map(|p| p.parse::<u64>().ok());
    let (a, b, c) = (it.next()??, it.next()??, it.next()??);
    Some(a * 1_000_000 + b * 10 + c)
}

/// Default magnitude: VT, else BT.
fn mags(bt: Option<f64>, vt: Option<f64>) -> [f32; 3] {
    [nan(vt.or(bt)), nan(vt), nan(bt)]
}

/// One line of `tyc2.dat`.
pub fn parse_main(line: &str) -> Option<Row> {
    let f: Vec<&str> = line.split('|').collect();
    if f.len() < 31 {
        return None;
    }
    let id = tyc_id(f[0])?;
    let m = mags(field(&f, 17), field(&f, 19));
    if f[1].trim() == "X" {
        // No mean position: the observed Tycho-2 position at its own epoch, no proper motion.
        let ep = 1990.0 + field(&f, 26)?;
        return Some(Row {
            id,
            ra_deg: field(&f, 24)?,
            dec_deg: field(&f, 25)?,
            epoch: ep as f32,
            pm_mas_yr: [f32::NAN; 2],
            pos_err_mas: [nan(field(&f, 28)), nan(field(&f, 29))],
            central_epoch: [
                ep as f32,
                (1990.0 + field(&f, 27).unwrap_or(ep - 1990.0)) as f32,
            ],
            pm_err_mas_yr: [f32::NAN; 2],
            mags: m,
        });
    }
    Some(Row {
        id,
        ra_deg: field(&f, 2)?,
        dec_deg: field(&f, 3)?,
        epoch: 2000.0,
        pm_mas_yr: [nan(field(&f, 4)), nan(field(&f, 5))],
        pos_err_mas: [nan(field(&f, 6)), nan(field(&f, 7))],
        central_epoch: [
            field(&f, 10).unwrap_or(2000.0) as f32,
            field(&f, 11).unwrap_or(2000.0) as f32,
        ],
        pm_err_mas_yr: [nan(field(&f, 8)), nan(field(&f, 9))],
        mags: m,
    })
}

/// One line of `suppl_1.dat`: positions at J1991.25 from Hipparcos or Tycho-1.
pub fn parse_suppl(line: &str) -> Option<Row> {
    let f: Vec<&str> = line.split('|').collect();
    if f.len() < 17 {
        return None;
    }
    Some(Row {
        id: tyc_id(f[0])?,
        ra_deg: field(&f, 2)?,
        dec_deg: field(&f, 3)?,
        epoch: 1991.25,
        pm_mas_yr: [nan(field(&f, 4)), nan(field(&f, 5))],
        pos_err_mas: [nan(field(&f, 6)), nan(field(&f, 7))],
        central_epoch: [1991.25; 2],
        pm_err_mas_yr: [nan(field(&f, 8)), nan(field(&f, 9))],
        mags: mags(field(&f, 11), field(&f, 13)),
    })
}

fn read_lines(
    path: &Path,
    parse: fn(&str) -> Option<Row>,
    rows: &mut Vec<Row>,
) -> Result<(), CatalogError> {
    let io = |source| CatalogError::Io {
        path: path.into(),
        source,
    };
    let file = std::fs::File::open(path).map_err(io)?;
    for (n, line) in BufReader::with_capacity(1 << 20, file).lines().enumerate() {
        let line = line.map_err(io)?;
        if line.trim().is_empty() {
            continue;
        }
        rows.push(parse(&line).ok_or_else(|| CatalogError::Malformed {
            path: path.into(),
            reason: format!("line {} is not a Tycho-2 record", n + 1),
        })?);
    }
    Ok(())
}

/// Every Tycho-2 record in the directory at `path` (main catalogue, then supplement 1), with the
/// files they came from. Refuses compressed files and missing pieces.
pub fn read_rows(path: impl AsRef<Path>) -> Result<(Files, Vec<Row>), CatalogError> {
    let files = Files::find(path.as_ref());
    if !files.compressed.is_empty() {
        return Err(CatalogError::NotFound(format!(
            "Tycho-2 files in {} are still compressed; decompress them first (gunzip {})",
            files.dir.display(),
            files
                .compressed
                .iter()
                .filter_map(|p| p.file_name())
                .map(|n| n.to_string_lossy().into_owned())
                .collect::<Vec<_>>()
                .join(" ")
        )));
    }
    if files.main.is_empty() {
        return Err(CatalogError::NotFound(format!(
            "no tyc2.dat or tyc2.dat.00 … tyc2.dat.19 in {}",
            files.dir.display()
        )));
    }
    if !files.missing_pieces.is_empty() {
        return Err(CatalogError::NotFound(format!(
            "Tycho-2 pieces missing from {}: {}",
            files.dir.display(),
            files
                .missing_pieces
                .iter()
                .map(|k| format!("tyc2.dat.{k:02}"))
                .collect::<Vec<_>>()
                .join(", ")
        )));
    }
    let mut rows = Vec::with_capacity((MAIN_RECORDS + SUPPL_1_RECORDS) as usize);
    for p in &files.main {
        read_lines(p, parse_main, &mut rows)?;
    }
    if let Some(p) = &files.suppl_1 {
        read_lines(p, parse_suppl, &mut rows)?;
    }
    Ok((files, rows))
}

pub fn open(path: impl AsRef<Path>) -> Result<DenseCatalog, CatalogError> {
    let (files, rows) = read_rows(path)?;
    Ok(DenseCatalog::new(
        CatalogId {
            name: "Tycho-2".into(),
            release: "2000".into(),
            location: files.dir.display().to_string(),
        },
        [Band::Default, Band::TychoVT, Band::TychoBT],
        rows,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Catalog, StarQuery};
    use fayde_core::{Epoch, SkyPos};

    // MAIN and MAIN_X are real lines from tyc2.dat.00 (TYC 1-8-1 and TYC 1-41-1);
    // SUPPL follows the I/259 ReadMe byte-by-byte description.
    pub(crate) const MAIN: &str = "0001 00008 1| |  2.31750494|  2.23184345|  -16.3|   -9.0| 68| 73| 1.7| 1.8|1958.89|1951.94| 4|1.0|1.0|0.9|1.0|12.146|0.158|12.146|0.223|999| |         |  2.31754222|  2.23186444|1.67|1.54| 88.0|100.8| |-0.2";
    pub(crate) const MAIN_X: &str = "0001 00041 1|X|            |            |       |       |   |   |    |    |       |       |  |   |   |   |   |13.035|0.320|12.235|0.220|999| |         |  1.80874194|  2.31573611|1.75|1.77|112.2|148.2| | 0.0";
    pub(crate) const SUPPL: &str = "0001 00039 1|T|  0.89155075|  0.73052883|       |       | 33.5| 35.7|     |     | | 9.934|0.025|10.031|0.037|999| |       ";

    #[test]
    fn mean_position_record() {
        let r = parse_main(MAIN).unwrap();
        assert_eq!(r.id, 1_000_081);
        assert_eq!(
            (r.ra_deg, r.dec_deg, r.epoch),
            (2.31750494, 2.23184345, 2000.0)
        );
        assert_eq!(r.pm_mas_yr, [-16.3, -9.0]);
        assert_eq!(r.pos_err_mas, [68.0, 73.0]);
        assert_eq!(r.central_epoch, [1958.89, 1951.94]);
        assert_eq!(r.mags, [12.146, 12.146, 12.146]);
    }

    #[test]
    fn observed_position_record() {
        let r = parse_main(MAIN_X).unwrap();
        assert_eq!(r.id, 1_000_411);
        assert_eq!((r.ra_deg, r.dec_deg), (1.80874194, 2.31573611));
        assert_eq!(r.central_epoch, [1991.75, 1991.77]);
        assert!((r.epoch - 1991.75).abs() < 1e-3);
        assert!(!r.has_proper_motion());
        assert_eq!(r.pos_err_mas, [112.2, 148.2]);
        assert_eq!(r.mags, [12.235, 12.235, 13.035]);
    }

    #[test]
    fn supplement_record() {
        let r = parse_suppl(SUPPL).unwrap();
        assert_eq!((r.epoch, r.mags[0], r.mags[2]), (1991.25, 10.031, 9.934));
        assert!(!r.has_proper_motion());
    }

    #[test]
    fn opens_a_directory_and_answers_cones() {
        let dir = std::env::temp_dir().join(format!("fayde-tycho2-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("tyc2.dat"), format!("{MAIN}\n{MAIN_X}\n")).unwrap();
        std::fs::write(dir.join("suppl_1.dat"), format!("{SUPPL}\n")).unwrap();
        let cat = open(&dir).unwrap();
        assert_eq!(cat.len(), 3);
        assert_eq!(cat.id().name, "Tycho-2");
        let q = StarQuery {
            epoch: Epoch::julian_year(2025.0),
            ..StarQuery::default()
        };
        let near = cat
            .cone(
                SkyPos::from_degrees(2.3, 2.2).unwrap(),
                0.1f64.to_radians(),
                &q,
            )
            .unwrap();
        assert_eq!(near.iter().map(|s| s.id).collect::<Vec<_>>(), [1_000_081]);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn reports_compressed_and_missing_pieces() {
        let dir = std::env::temp_dir().join(format!("fayde-tycho2-gz-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("tyc2.dat.00"), format!("{MAIN}\n")).unwrap();
        std::fs::write(dir.join("tyc2.dat.01.gz"), b"").unwrap();
        let f = Files::find(&dir);
        assert!(f.found() && !f.complete());
        assert_eq!(f.missing_pieces, (2..20).collect::<Vec<_>>());
        assert_eq!(f.compressed.len(), 1);
        let e = open(&dir).err().unwrap().to_string();
        assert!(e.contains("gunzip tyc2.dat.01.gz"), "{e}");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
