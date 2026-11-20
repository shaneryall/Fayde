//! Epochs as Julian years, with J2000.0 at 2000.0, and their conversion from Julian and modified
//! Julian dates.
//!
//! The year is 2000 + (MJD − 51 544.5) / 365.25, where MJD = JD − 2 400 000.5. A date is taken
//! in the time scale it is given in; none is converted. The plausible range,
//! [`Epoch::PLAUSIBLE_YEARS`] (Julian years 1800 to 2200), is Fayde's own choice; see
//! docs/references.md.

#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Epoch(f64);

// J2000.0 is JD 2 451 545.0, which is MJD 51 544.5.
const MJD_J2000: f64 = 51_544.5;
// The Julian year is exactly 365.25 days.
const DAYS_PER_JULIAN_YEAR: f64 = 365.25;

impl Epoch {
    // The Julian epoch J2000.0 (JD 2 451 545.0).
    pub const J2000: Epoch = Epoch(2000.0);

    // Fayde choice; see docs/references.md.
    pub const PLAUSIBLE_YEARS: std::ops::RangeInclusive<f64> = 1800.0..=2200.0;

    pub fn is_plausible(self) -> bool {
        Self::PLAUSIBLE_YEARS.contains(&self.0)
    }

    pub fn julian_year(year: f64) -> Option<Self> {
        year.is_finite().then_some(Self(year))
    }

    pub fn from_mjd(mjd: f64) -> Option<Self> {
        Self::julian_year(2000.0 + (mjd - MJD_J2000) / DAYS_PER_JULIAN_YEAR)
    }

    pub fn from_jd(jd: f64) -> Option<Self> {
        // MJD = JD − 2 400 000.5, the definition of the modified Julian date.
        Self::from_mjd(jd - 2_400_000.5)
    }

    pub fn year(self) -> f64 {
        self.0
    }

    pub fn years_since(self, other: Epoch) -> f64 {
        self.0 - other.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn conversions() {
        assert_eq!(Epoch::from_mjd(51_544.5), Some(Epoch::J2000));
        assert_eq!(Epoch::from_jd(2_451_545.0), Some(Epoch::J2000));
        let e = Epoch::from_mjd(51_544.5 + 365.25 * 26.0).unwrap();
        assert!((e.year() - 2026.0).abs() < 1e-12);
        assert!(Epoch::julian_year(f64::NAN).is_none());
        assert!(e.is_plausible() && Epoch::J2000.is_plausible());
        assert!(!Epoch::from_mjd(2_459_175.2).unwrap().is_plausible());
        assert!(!Epoch::julian_year(1.0).unwrap().is_plausible());
    }
}
