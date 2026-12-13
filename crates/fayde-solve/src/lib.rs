//! Plate solving from image centroids and a star catalog. Start with [`solve_auto`].
//!
//! A [`SolveRequest`] holds the frame size, the source list in zero-based pixels, the [`Priors`]
//! on pointing, scale, roll and parity, the [`Policy`] and, optionally, a previous frame's WCS.
//! [`solve_auto`] reads stars through a [`fayde_catalog::Catalog`] and patterns from pattern
//! indexes ([`fayde_index::Index`]), and returns an [`Outcome`]: a [`Solution`] with its WCS,
//! matches and [`WcsCovariance`], or the reason it abstained; a malformed request or a catalog
//! failure is a [`SolveError`]. [`solve()`] needs no index, but a
//! pointing and a tight scale prior. [`verify_wcs`] scores a given WCS, [`refine_wcs`] refits one,
//! and [`stars_at`] finds the catalog stars at given positions. The `fayde-api`, `fayde-cli`,
//! `fayde-fits` and `fayde-py` crates use this crate.

#![forbid(unsafe_code)]

mod at;
mod fit;
mod grid;
mod hash;
mod refset;
mod request;
mod solve;
mod verify;

pub use at::{stars_at, AtOptions, AtPosition, AtResult, AtStar, CONSISTENT_P};
pub use fit::WcsCovariance;
pub use request::{
    Frame, Match, Outcome, PointingPrior, Policy, Priors, RollPrior, ScalePrior, Solution,
    SolveError, SolveMethod, SolveRequest, Source, StageTrace, Trail, Verification,
};
pub use solve::{
    refine_wcs, solve, solve_auto, solve_auto_after, solve_auto_after_with_centers,
    solve_auto_after_with_ranked_refit, solve_with_index, solve_with_indexes, verify_wcs,
};
