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
