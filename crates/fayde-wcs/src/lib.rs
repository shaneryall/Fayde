//! World coordinate systems for the Fayde astrometric plate solver: the gnomonic (TAN)
//! projection, SIP distortion, and FITS WCS header cards.
//!
//! [`TanWcs`] maps pixels to the sky through `CRPIX`, a CD matrix in degrees per pixel and
//! `CRVAL`; [`Wcs`] adds optional [`Sip`] polynomials. [`Header`] parses FITS cards, and
//! [`Wcs::from_header`] and [`Wcs::to_cards`] read and write a WCS. [`carry_wcs`] moves a solved
//! WCS to another frame by the change in pointing and roll. Pixel positions are 0-based in these
//! types and 1-based in the cards. `fayde-solve`, `fayde-fits`, `fayde-api`, `fayde-cli` and
//! `fayde-py` depend on this crate.

#![forbid(unsafe_code)]

mod carry;
mod error;
pub mod header;
pub mod sip;
mod tan;

pub use carry::{carry_wcs, rotate, rotation_between};
pub use error::WcsError;
pub use header::{Header, Value};
pub use sip::{Poly, Sip, Wcs};
pub use tan::{gnomonic, gnomonic_inverse, Parity, TanWcs, TangentPlane};
