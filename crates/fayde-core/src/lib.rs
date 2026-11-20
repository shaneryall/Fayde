//! Core types for the Fayde astrometric plate solver: sky positions, unit vectors, pixel
//! conventions, epochs, and elementary functions that return the same bits on every supported
//! platform (macOS, Linux and Windows).
//!
//! [`SkyPos`] holds right ascension and declination in radians, and [`UnitVector`] the same
//! direction as a Cartesian unit vector. [`PixelPos`] is 0-based, with the first pixel centered
//! at (0, 0); [`PixelConvention`] converts to and from FITS 1-based positions. [`Epoch`] is a
//! Julian year. [`Portable`] gives sine, arctangent, logarithm and the other elementary
//! functions through the `libm` crate, so index files and hashes match across machines. [`deg`]
//! and [`arcsec`] convert to radians. Every other Fayde crate depends on this one.

#![forbid(unsafe_code)]

pub mod epoch;
#[doc(hidden)]
pub mod fsutil;
pub mod math;
pub mod pixel;
pub mod sky;

pub use epoch::Epoch;
pub use math::Portable;
pub use pixel::{PixelConvention, PixelPos};
pub use sky::{SkyPos, UnitVector};

#[inline]
pub fn deg(value: f64) -> f64 {
    value.to_radians()
}

#[inline]
pub fn arcsec(value: f64) -> f64 {
    (value / 3600.0).to_radians()
}

#[inline]
pub fn to_arcsec(radians: f64) -> f64 {
    radians.to_degrees() * 3600.0
}
