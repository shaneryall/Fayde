//! Pattern lookups within a sky region.
//!
//! Fayde uses the HEALPix cell of a pattern's first star to narrow format 3 lookups. For each
//! candidate shape key, [`crate::SortedPatterns`] uses binary search on cell numbers to find
//! patterns whose first star lies in a candidate cell. Format 2 searches its usual candidates.
//! Both formats return the same matches with all four stars in the [`Region`]. Narrowing lookups
//! by the cell order is a Fayde choice.

use std::ops::Range;

use fayde_core::UnitVector;

use crate::{healpix::Healpix, pattern::angle, sorted::CELL_NSIDE};

/// Allowance for the distance from a point to its cell center, in cell sides. At each tested
/// resolution from `nside` 1 to [`CELL_NSIDE`], the sampled distances were below 1.03 cell sides.
/// The search uses 1.5 cell sides to leave a margin.
const CELL_REACH: f64 = 1.5;

/// A sky region defined by a center and an angular radius in radians.
#[derive(Debug, Clone, PartialEq)]
pub struct Region {
    center: [f64; 3],
    radius: f64,
    /// Candidate cells at [`CELL_NSIDE`], in ascending, disjoint, half-open ranges of nested
    /// cell numbers.
    cells: Vec<Range<u16>>,
}

impl Region {
    /// Creates a region within `radius` radians of `center`. Starting at the 12 base cells,
    /// the search skips a cell and its descendants if the distance between the two centers
    /// exceeds `radius` plus 1.5 cell sides at that resolution. A negative or NaN radius
    /// matches no stars.
    pub fn new(center: UnitVector, radius: f64) -> Self {
        // Descend the nested cells from the 12 base cells, dropping a cell, and with it all its
        // children, when no point of it can lie within the radius. Children are visited in
        // increasing order, so the cells kept come out in increasing order too.
        let mut cells: Vec<Range<u16>> = Vec::new();
        let mut stack: Vec<(u32, u64)> = (0..12).rev().map(|p| (1, p)).collect();
        while let Some((nside, p)) = stack.pop() {
            let grid = Healpix::new(nside).expect("nside is a power of two");
            if angle(&grid.centre(p).0, &center.0) > radius + CELL_REACH * grid.pixel_side() {
                continue;
            }
            if nside < CELL_NSIDE {
                stack.extend((4 * p..4 * p + 4).rev().map(|c| (2 * nside, c)));
                continue;
            }
            let cell = p as u16;
            match cells.last_mut() {
                Some(last) if last.end == cell => last.end = cell + 1,
                _ => cells.push(cell..cell + 1),
            }
        }
        Self {
            center: center.0,
            radius,
            cells,
        }
    }

    pub fn center(&self) -> UnitVector {
        UnitVector(self.center)
    }

    pub fn radius(&self) -> f64 {
        self.radius
    }

    /// Returns `true` if the angular distance from `v` to the center is at most the radius.
    pub fn contains(&self, v: &[f64; 3]) -> bool {
        angle(v, &self.center) <= self.radius
    }

    /// Returns the candidate cell ranges for the first star of a pattern.
    pub(crate) fn cells(&self) -> &[Range<u16>] {
        &self.cells
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fayde_core::Portable;

    fn uniform(seed: u64) -> impl FnMut() -> f64 {
        let mut s = seed;
        move || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    fn random_vector(rnd: &mut impl FnMut() -> f64) -> [f64; 3] {
        let z = 2.0 * rnd() - 1.0;
        let phi = std::f64::consts::TAU * rnd();
        let r = (1.0 - z * z).sqrt();
        [r * phi.pcos(), r * phi.psin(), z]
    }

    #[test]
    fn no_point_lies_farther_from_its_cell_center_than_the_reach_allows() {
        let mut rnd = uniform(0x9E37_79B9_7F4A_7C15);
        let mut nside = 1;
        while nside <= CELL_NSIDE {
            let grid = Healpix::new(nside).unwrap();
            let worst = (0..300_000)
                .map(|_| {
                    let v = random_vector(&mut rnd);
                    angle(&v, &grid.centre(grid.pixel(UnitVector(v))).0)
                })
                .fold(0.0, f64::max);
            // The reach must exceed the worst case with room to spare.
            assert!(
                worst < CELL_REACH / 1.4 * grid.pixel_side(),
                "{nside} {worst}"
            );
            nside *= 2;
        }
    }

    #[test]
    fn the_descent_keeps_every_cell_that_a_scan_of_all_cells_keeps() {
        let grid = Healpix::new(CELL_NSIDE).unwrap();
        let mut rnd = uniform(0xD15C);
        for _ in 0..100 {
            let center = random_vector(&mut rnd);
            let radius = (8.0 * rnd()).to_radians();
            let region = Region::new(UnitVector(center), radius);
            let cells: Vec<u16> = region.cells().iter().flat_map(|r| r.clone()).collect();
            assert!(cells.windows(2).all(|w| w[0] < w[1]));
            // Every cell with a point inside the region is kept, among them every cell whose
            // center lies in the region.
            for c in 0..grid.npix() {
                if angle(&grid.centre(c).0, &center) <= radius {
                    assert!(cells.contains(&(c as u16)), "{c}");
                }
            }
        }
    }

    #[test]
    fn every_point_of_the_region_lies_in_one_of_its_cells() {
        let grid = Healpix::new(CELL_NSIDE).unwrap();
        let mut rnd = uniform(0x5EED);
        for _ in 0..200 {
            let center = random_vector(&mut rnd);
            let region = Region::new(UnitVector(center), (6.0 * rnd()).to_radians());
            for _ in 0..500 {
                let v = random_vector(&mut rnd);
                if !region.contains(&v) {
                    continue;
                }
                let cell = grid.pixel(UnitVector(v)) as u16;
                assert!(region.cells().iter().any(|r| r.contains(&cell)));
            }
            // Near the center too, where most points of a small region lie.
            for _ in 0..500 {
                let v = center.map(|c| c + 0.05 * (rnd() - 0.5));
                let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                let v = v.map(|c| c / n);
                if region.contains(&v) {
                    let cell = grid.pixel(UnitVector(v)) as u16;
                    assert!(region.cells().iter().any(|r| r.contains(&cell)));
                }
            }
        }
    }

    #[test]
    fn a_radius_that_is_nan_or_negative_keeps_nothing() {
        for radius in [f64::NAN, -1.0] {
            let region = Region::new(UnitVector([0.0, 0.0, 1.0]), radius);
            assert!(!region.contains(&[0.0, 0.0, 1.0]));
        }
    }
}
