//! Star catalogs for Fayde: the [`Catalog`] trait, readers for UCAC4, Tycho-2, star tables and
//! `.fcat` files, and proper-motion propagation.
//!
//! [`open()`] opens the catalog at a path in any supported [`Format`]. A [`Catalog`] answers cone
//! searches ([`Catalog::cone`], [`Catalog::cone_brightest`]) and scans ([`Catalog::scan`]) for a
//! [`StarQuery`]; the file-backed catalogs move [`Star`]s to the query's epoch, J2000 when it gives
//! none ([`propagate`]), while [`memory::MemoryCatalog`] returns them as stored. Radii are in
//! radians, position errors in mas, proper motions in mas/yr. A query is strict by default: a UCAC4
//! zone file that a cone needs and that is missing is an error, so an empty cone is never mistaken
//! for empty sky (Fayde's own choice; see docs/references.md). `fayde-index`, `fayde-solve`,
//! `fayde-api` and `fayde-cli` use it.
#![forbid(unsafe_code)]

pub mod dense;
mod error;
pub mod fcat;
pub mod memory;
pub mod open;
pub mod propagate;
pub mod table;
pub mod tiles;
pub mod tycho2;
pub mod ucac4;

use fayde_core::{Epoch, SkyPos};

pub use error::CatalogError;
pub use open::{open, Format};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CatalogId {
    pub name: String,
    pub release: String,
    pub location: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Band {
    #[default]
    Default,
    UcacModel,
    UcacAperture,
    ApassB,
    ApassV,
    ApassG,
    ApassR,
    ApassI,
    TwoMassJ,
    TwoMassH,
    TwoMassK,
    TychoBT,
    TychoVT,
    GaiaG,
    GaiaBP,
    GaiaRP,
    /// The single magnitude column of an imported table, whatever its band.
    Table,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StarQuery {
    pub epoch: Option<Epoch>,
    pub mag_max: Option<f32>,
    pub band: Band,
    pub require_proper_motion: bool,
    pub strict: bool,
}

impl Default for StarQuery {
    fn default() -> Self {
        Self {
            epoch: None,
            mag_max: None,
            band: Band::Default,
            require_proper_motion: false,
            strict: true,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Star {
    pub id: u64,
    pub pos: SkyPos,
    pub mag: Option<f32>,
    pub pos_err_mas: [f32; 2],
    pub pm_mas_yr: [Option<f32>; 2],
}

pub trait Catalog {
    fn id(&self) -> CatalogId;

    /// The fingerprint of the source data, when the catalog records one.
    fn fingerprint(&self) -> Option<&str> {
        None
    }

    /// Julian year of the stored positions, or None if the epoch varies by star or is unknown.
    fn reference_epoch(&self) -> Option<f64> {
        None
    }

    /// Return stars within the angular radius (radians) at the query epoch.
    fn cone(
        &self,
        centre: SkyPos,
        radius: f64,
        query: &StarQuery,
    ) -> Result<Vec<Star>, CatalogError>;

    fn cone_brightest(
        &self,
        centre: SkyPos,
        radius: f64,
        query: &StarQuery,
        n: usize,
    ) -> Result<Vec<Star>, CatalogError> {
        Ok(brightest_first(self.cone(centre, radius, query)?, n))
    }

    fn scan(&self, query: &StarQuery, visit: &mut dyn FnMut(Star)) -> Result<(), CatalogError>;

    /// Whether the catalogue holds every star a cone of `radius` radians around `centre` needs at
    /// `epoch`. A catalogue in tiles lacks the bands that weren't downloaded; others hold what
    /// they hold, and a strict cone reports what is missing.
    fn covers(&self, _centre: SkyPos, _radius: f64, _epoch: Epoch) -> bool {
        true
    }

    /// The faintest magnitude the catalogue was cut at, when it records one.
    fn mag_limit(&self) -> Option<f32> {
        None
    }
}

impl<C: Catalog + ?Sized> Catalog for Box<C> {
    fn fingerprint(&self) -> Option<&str> {
        (**self).fingerprint()
    }

    fn reference_epoch(&self) -> Option<f64> {
        (**self).reference_epoch()
    }

    fn id(&self) -> CatalogId {
        (**self).id()
    }

    fn cone(
        &self,
        centre: SkyPos,
        radius: f64,
        query: &StarQuery,
    ) -> Result<Vec<Star>, CatalogError> {
        (**self).cone(centre, radius, query)
    }

    fn cone_brightest(
        &self,
        centre: SkyPos,
        radius: f64,
        query: &StarQuery,
        n: usize,
    ) -> Result<Vec<Star>, CatalogError> {
        (**self).cone_brightest(centre, radius, query, n)
    }

    fn scan(&self, query: &StarQuery, visit: &mut dyn FnMut(Star)) -> Result<(), CatalogError> {
        (**self).scan(query, visit)
    }

    fn covers(&self, centre: SkyPos, radius: f64, epoch: Epoch) -> bool {
        (**self).covers(centre, radius, epoch)
    }

    fn mag_limit(&self) -> Option<f32> {
        (**self).mag_limit()
    }
}

impl<C: Catalog + ?Sized> Catalog for &C {
    fn fingerprint(&self) -> Option<&str> {
        (**self).fingerprint()
    }

    fn reference_epoch(&self) -> Option<f64> {
        (**self).reference_epoch()
    }

    fn id(&self) -> CatalogId {
        (**self).id()
    }

    fn cone(
        &self,
        centre: SkyPos,
        radius: f64,
        query: &StarQuery,
    ) -> Result<Vec<Star>, CatalogError> {
        (**self).cone(centre, radius, query)
    }

    fn cone_brightest(
        &self,
        centre: SkyPos,
        radius: f64,
        query: &StarQuery,
        n: usize,
    ) -> Result<Vec<Star>, CatalogError> {
        (**self).cone_brightest(centre, radius, query, n)
    }

    fn scan(&self, query: &StarQuery, visit: &mut dyn FnMut(Star)) -> Result<(), CatalogError> {
        (**self).scan(query, visit)
    }

    fn covers(&self, centre: SkyPos, radius: f64, epoch: Epoch) -> bool {
        (**self).covers(centre, radius, epoch)
    }

    fn mag_limit(&self) -> Option<f32> {
        (**self).mag_limit()
    }
}

/// A deeper catalogue where it holds a cone, and a catalogue of the same release everywhere
/// else, such as Gaia DR3 to G = 17 in the downloaded bands and to G = 15 over the whole sky.
/// Each cone is answered by one of the two, so a search that strays outside the deeper
/// catalogue's bands still finds stars. Fayde choice.
pub struct Fallback<'a> {
    pub deep: &'a dyn Catalog,
    pub main: &'a dyn Catalog,
}

impl Fallback<'_> {
    fn pick(&self, centre: SkyPos, radius: f64, query: &StarQuery) -> &dyn Catalog {
        if self
            .deep
            .covers(centre, radius, query.epoch.unwrap_or(Epoch::J2000))
        {
            self.deep
        } else {
            self.main
        }
    }
}

impl Catalog for Fallback<'_> {
    fn fingerprint(&self) -> Option<&str> {
        self.deep.fingerprint()
    }

    fn reference_epoch(&self) -> Option<f64> {
        self.deep.reference_epoch()
    }

    fn id(&self) -> CatalogId {
        self.deep.id()
    }

    fn cone(
        &self,
        centre: SkyPos,
        radius: f64,
        query: &StarQuery,
    ) -> Result<Vec<Star>, CatalogError> {
        self.pick(centre, radius, query).cone(centre, radius, query)
    }

    fn cone_brightest(
        &self,
        centre: SkyPos,
        radius: f64,
        query: &StarQuery,
        n: usize,
    ) -> Result<Vec<Star>, CatalogError> {
        self.pick(centre, radius, query)
            .cone_brightest(centre, radius, query, n)
    }

    /// The whole sky comes from the main catalogue.
    fn scan(&self, query: &StarQuery, visit: &mut dyn FnMut(Star)) -> Result<(), CatalogError> {
        self.main.scan(query, visit)
    }

    fn covers(&self, centre: SkyPos, radius: f64, epoch: Epoch) -> bool {
        self.deep.covers(centre, radius, epoch) || self.main.covers(centre, radius, epoch)
    }

    fn mag_limit(&self) -> Option<f32> {
        self.deep.mag_limit()
    }
}

pub fn brightest_first(stars: Vec<Star>, n: usize) -> Vec<Star> {
    let mut ranked: Vec<(f32, Star)> = stars
        .into_iter()
        .filter_map(|s| s.mag.filter(|m| m.is_finite()).map(|m| (m, s)))
        .collect();
    ranked.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.id.cmp(&b.1.id)));
    ranked.truncate(n);
    ranked.into_iter().map(|(_, s)| s).collect()
}
