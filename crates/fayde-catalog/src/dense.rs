//! A catalogue held in memory and sorted by declination. The Tycho-2 reader, plain tables
//! (CSV and similar) and imported `.fcat` files all turn their records into [`Row`]s and share
//! the cone search, epoch propagation and error growth here.

use fayde_core::{Epoch, Portable, SkyPos};

use crate::{
    propagate::{grow_error, propagate_in, LocalFrame, MAS},
    Band, Catalog, CatalogError, CatalogId, Star, StarQuery,
};

/// Proper-motion uncertainty assumed for a star whose catalogue gives none.
pub const DEFAULT_SIGMA_PM_MAS_YR: f32 = 50.0;

/// One catalogue star. Missing values are NaN, which keeps a row compact (72 bytes).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Row {
    pub id: u64,
    pub ra_deg: f64,
    pub dec_deg: f64,
    /// Julian year of `ra_deg` and `dec_deg`.
    pub epoch: f32,
    pub pm_mas_yr: [f32; 2],
    /// Position uncertainty (RA·cos Dec, Dec) at `central_epoch`.
    pub pos_err_mas: [f32; 2],
    pub central_epoch: [f32; 2],
    pub pm_err_mas_yr: [f32; 2],
    /// Magnitudes in the bands the catalogue lists; `mags[0]` is the default band.
    pub mags: [f32; 3],
}

fn some(v: f32) -> Option<f32> {
    v.is_finite().then_some(v)
}

impl Row {
    pub fn has_proper_motion(&self) -> bool {
        self.pm_mas_yr.iter().all(|v| v.is_finite())
    }

    fn pos(&self) -> Option<SkyPos> {
        SkyPos::from_degrees(
            self.ra_deg.rem_euclid(360.0),
            self.dec_deg.clamp(-90.0, 90.0),
        )
    }
}

pub(crate) struct Shape<'a> {
    pub bands: &'a [Band; 3],
}

impl Shape<'_> {
    pub(crate) fn mag(&self, row: &Row, band: Band) -> Option<f32> {
        if band == Band::Default {
            return some(row.mags[0]);
        }
        self.bands
            .iter()
            .position(|b| *b == band)
            .and_then(|i| some(row.mags[i]))
    }

    /// The star at the query epoch with its unit vector, or None when the query's magnitude or
    /// proper-motion filter rejects it.
    pub(crate) fn star(&self, row: &Row, query: &StarQuery) -> Option<(Star, [f64; 3])> {
        let mag = self.mag(row, query.band);
        if let Some(limit) = query.mag_max {
            if !mag.is_some_and(|m| m <= limit) {
                return None;
            }
        }
        let has_pm = row.has_proper_motion();
        if query.require_proper_motion && !has_pm {
            return None;
        }
        let pos = row.pos()?;
        let from = Epoch::julian_year(f64::from(row.epoch))?;
        let target = query.epoch.unwrap_or(Epoch::J2000);
        let pm = if has_pm {
            [f64::from(row.pm_mas_yr[0]), f64::from(row.pm_mas_yr[1])]
        } else {
            [0.0, 0.0]
        };
        let (pos, v) = propagate_in(&LocalFrame::at(pos), pos, pm, from, target);
        let grow = |k: usize| {
            let sigma_pm = some(row.pm_err_mas_yr[k]).unwrap_or(DEFAULT_SIGMA_PM_MAS_YR);
            let central = Epoch::julian_year(f64::from(row.central_epoch[k])).unwrap_or(from);
            let sigma = some(row.pos_err_mas[k]).unwrap_or(0.0);
            grow_error(f64::from(sigma), central, f64::from(sigma_pm), target) as f32
        };
        Some((
            Star {
                id: row.id,
                pos,
                mag,
                pos_err_mas: [grow(0), grow(1)],
                pm_mas_yr: [
                    has_pm.then_some(row.pm_mas_yr[0]),
                    has_pm.then_some(row.pm_mas_yr[1]),
                ],
            },
            v,
        ))
    }
}

/// How far (radians) any star can move between the catalogue epochs and `target`.
pub(crate) fn motion_pad(max_pm_mas_yr: f64, epochs: [f64; 2], target: Epoch) -> f64 {
    let dt = (target.year() - epochs[0])
        .abs()
        .max((target.year() - epochs[1]).abs());
    max_pm_mas_yr * dt * MAS
}

pub(crate) fn within(v: [f64; 3], centre: [f64; 3], radius: f64) -> bool {
    let dot = v[0] * centre[0] + v[1] * centre[1] + v[2] * centre[2];
    dot >= radius.pcos() - 1e-15
}

pub struct DenseCatalog {
    id: CatalogId,
    bands: [Band; 3],
    rows: Vec<Row>,
    max_pm_mas_yr: f64,
    epochs: [f64; 2],
}

impl DenseCatalog {
    /// `bands[0]` names the default magnitude; give `Band::Default` for unused slots.
    pub fn new(id: CatalogId, bands: [Band; 3], mut rows: Vec<Row>) -> Self {
        rows.retain(|r| r.ra_deg.is_finite() && r.dec_deg.is_finite());
        rows.sort_by(|a, b| a.dec_deg.total_cmp(&b.dec_deg).then(a.id.cmp(&b.id)));
        let max_pm_mas_yr = rows
            .iter()
            .filter(|r| r.has_proper_motion())
            .map(|r| f64::from(r.pm_mas_yr[0]).phypot(f64::from(r.pm_mas_yr[1])))
            .fold(0.0, f64::max);
        let epochs = rows.iter().fold([f64::MAX, f64::MIN], |[lo, hi], r| {
            [lo.min(f64::from(r.epoch)), hi.max(f64::from(r.epoch))]
        });
        Self {
            id,
            bands,
            rows,
            max_pm_mas_yr,
            epochs: if epochs[0] <= epochs[1] {
                epochs
            } else {
                [2000.0; 2]
            },
        }
    }

    pub fn rows(&self) -> &[Row] {
        &self.rows
    }

    pub fn len(&self) -> usize {
        self.rows.len()
    }

    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }

    fn shape(&self) -> Shape<'_> {
        Shape { bands: &self.bands }
    }
}

impl Catalog for DenseCatalog {
    fn fingerprint(&self) -> Option<&str> {
        self.id.release.strip_prefix("table-")
    }

    fn reference_epoch(&self) -> Option<f64> {
        (self.epochs[0] == self.epochs[1]).then_some(self.epochs[0])
    }

    fn id(&self) -> CatalogId {
        self.id.clone()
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
        let reach = radius + motion_pad(self.max_pm_mas_yr, self.epochs, target) + 1e-9;
        let dec0 = centre.to_degrees().1;
        let lo = dec0 - reach.to_degrees();
        let hi = dec0 + reach.to_degrees();
        let start = self.rows.partition_point(|r| r.dec_deg < lo);
        let end = self.rows.partition_point(|r| r.dec_deg <= hi);
        let c = centre.to_unit_vector().0;
        let shape = self.shape();
        Ok(self.rows[start..end]
            .iter()
            .filter_map(|row| shape.star(row, query))
            .filter(|(_, v)| within(*v, c, radius))
            .map(|(s, _)| s)
            .collect())
    }

    fn scan(&self, query: &StarQuery, visit: &mut dyn FnMut(Star)) -> Result<(), CatalogError> {
        let shape = self.shape();
        for row in &self.rows {
            if let Some((star, _)) = shape.star(row, query) {
                visit(star);
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(id: u64, ra: f64, dec: f64, mag: f32) -> Row {
        Row {
            id,
            ra_deg: ra,
            dec_deg: dec,
            epoch: 2016.0,
            pm_mas_yr: [f32::NAN; 2],
            pos_err_mas: [1.0; 2],
            central_epoch: [2016.0; 2],
            pm_err_mas_yr: [f32::NAN; 2],
            mags: [mag, f32::NAN, f32::NAN],
        }
    }

    fn cat_id() -> CatalogId {
        CatalogId {
            name: "test".into(),
            release: String::new(),
            location: String::new(),
        }
    }

    #[test]
    fn cone_matches_brute_force() {
        let mut rows = Vec::new();
        let mut id = 0;
        for i in 0..60 {
            for j in 0..30 {
                id += 1;
                rows.push(row(
                    id,
                    f64::from(i) * 6.0,
                    -89.0 + f64::from(j) * 6.0,
                    10.0,
                ));
            }
        }
        let cat = DenseCatalog::new(cat_id(), [Band::Default; 3], rows.clone());
        for (ra, dec, r) in [(0.0, 0.0, 10.0), (359.0, 85.0, 9.0), (180.0, -89.0, 4.0)] {
            let c = SkyPos::from_degrees(ra, dec).unwrap();
            let r = f64::to_radians(r);
            let mut got: Vec<u64> = cat
                .cone(c, r, &StarQuery::default())
                .unwrap()
                .iter()
                .map(|s| s.id)
                .collect();
            got.sort();
            let want: Vec<u64> = rows
                .iter()
                .filter(|w| c.separation(SkyPos::from_degrees(w.ra_deg, w.dec_deg).unwrap()) <= r)
                .map(|w| w.id)
                .collect();
            assert_eq!(got, want, "cone at {ra},{dec}");
        }
    }

    #[test]
    fn propagates_from_the_row_epoch() {
        let mut r = row(1, 10.0, 0.0, 9.0);
        r.pm_mas_yr = [0.0, 1000.0];
        let cat = DenseCatalog::new(cat_id(), [Band::Default; 3], vec![r]);
        let q = StarQuery {
            epoch: Epoch::julian_year(2026.0),
            ..StarQuery::default()
        };
        let mut seen = Vec::new();
        cat.scan(&q, &mut |s| seen.push(s)).unwrap();
        let dec = seen[0].pos.to_degrees().1;
        assert!((dec * 3600.0 - 10.0).abs() < 1e-6, "moved {dec}");
        assert!(seen[0].pos_err_mas[0] > 400.0, "error grows with time");
    }

    #[test]
    fn missing_magnitude_fails_a_magnitude_limit() {
        let cat = DenseCatalog::new(
            cat_id(),
            [Band::Default; 3],
            vec![row(1, 0.0, 0.0, f32::NAN)],
        );
        let q = StarQuery {
            mag_max: Some(20.0),
            ..StarQuery::default()
        };
        let mut n = 0;
        cat.scan(&q, &mut |_| n += 1).unwrap();
        assert_eq!(n, 0);
    }
}
