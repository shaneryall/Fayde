//! The Rust side of the `fayde` Python package: the `fayde._native` extension module, built with
//! PyO3.
//!
//! It holds the `Solver` class (solve, verify or refit a source list or an image, and find
//! catalog stars at given positions), the `detect` function, and `cli_main`, which runs the
//! `fayde` command; all of them call `fayde-api` or `fayde-cli`. Options arrive as JSON text;
//! `Solver` methods return the JSON report and whether it is an error, and `detect` returns JSON
//! text.
//! The Python code in `python/fayde` wraps them. The Python API is
//! documented in docs/python.md.

use std::time::Duration;

use fayde_api::{
    build_request, AtCheck, AtPosition, Operation, PreparedImage, PreviousFrame, Report,
    RequestOptions, Solver as ApiSolver,
};
use fayde_core::{PixelConvention, SkyPos};
use fayde_fits::InstrumentProfile;
use fayde_solve::Source;
use fayde_wcs::{Header, Wcs};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use serde::Deserialize;
use serde_json::{Map, Value};

#[derive(Deserialize)]
#[serde(untagged)]
enum HeaderIn {
    Map(Map<String, Value>),
    Cards(Vec<String>),
}

impl HeaderIn {
    fn to_header(&self) -> Result<Header, String> {
        match self {
            HeaderIn::Cards(cards) => Ok(Header::parse_cards(cards.iter().map(String::as_str))),
            HeaderIn::Map(m) => fayde_api::header_from_json(m),
        }
    }
}

#[derive(Deserialize, Default)]
#[serde(deny_unknown_fields)]
struct Opts {
    width: Option<u32>,
    height: Option<u32>,
    ra: Option<f64>,
    dec: Option<f64>,
    radius: Option<f64>,
    pointing_sigma: Option<f64>,
    scale: Option<f64>,
    scale_sigma: Option<f64>,
    roll: Option<f64>,
    roll_sigma: Option<f64>,
    roll_max: Option<f64>,
    parity: Option<String>,
    trail_length: Option<f64>,
    trail_angle: Option<f64>,
    epoch: Option<f64>,
    deadline: Option<f64>,
    max_sip_order: Option<usize>,
    pixel_error: Option<f64>,
    accept_log_odds: Option<f64>,
    max_hypotheses: Option<u64>,
    #[serde(default)]
    no_priors: bool,
    #[serde(default)]
    no_pointing: bool,
    #[serde(default)]
    no_header_wcs: bool,
    #[serde(default)]
    search_outside_pointing: bool,
    #[serde(default)]
    relax_priors_on_failure: bool,
    header: Option<HeaderIn>,
    instrument: Option<Value>,
    instrument_path: Option<String>,
    wcs: Option<HeaderIn>,
    previous_wcs: Option<HeaderIn>,
    previous_header: Option<HeaderIn>,
    #[serde(default)]
    origin: u8,
    wcs_sigma_arcsec: Option<f64>,
    search_radius_arcsec: Option<f64>,
    max_stars: Option<usize>,
    fwhm: Option<f64>,
    detect_threshold: Option<f64>,
    saturation: Option<f64>,
    gain: Option<f64>,
    max_sources: Option<usize>,
    #[serde(default)]
    no_trails: bool,
}

impl Opts {
    fn detect_options(&self, profile: Option<&InstrumentProfile>) -> fayde_api::DetectOptions {
        fayde_api::DetectOptions {
            fwhm: self.fwhm,
            threshold: self.detect_threshold,
            saturation: self.saturation,
            gain: self.gain,
            max_sources: self.max_sources,
            trail_angle: self.trail_angle,
            charge_transfer: profile.and_then(|p| p.charge_transfer),
            epoch: self.epoch,
            periodic_pattern: profile.and_then(|p| p.periodic_pattern),
            points_only: self.no_trails,
        }
    }

    fn has_detect_options(&self) -> bool {
        self.fwhm.is_some()
            || self.detect_threshold.is_some()
            || self.saturation.is_some()
            || self.gain.is_some()
            || self.max_sources.is_some()
            || self.no_trails
    }
}

fn load_image(
    path: Option<String>,
    data: Option<&[u8]>,
    width: usize,
    height: usize,
    header: Option<&HeaderIn>,
) -> Result<fayde_fits::Image, String> {
    let mut image = match (path, data) {
        (Some(p), None) => fayde_fits::read_image(&p).map_err(|e| format!("{p}: {e}"))?,
        (None, Some(bytes)) => {
            let n = width
                .checked_mul(height)
                .filter(|n| n.checked_mul(4) == Some(bytes.len()))
                .ok_or_else(|| {
                    format!(
                        "image data is {} bytes, not {width} × {height} float32 values",
                        bytes.len()
                    )
                })?;
            let data = bytes
                .chunks_exact(4)
                .map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]))
                .collect::<Vec<_>>();
            debug_assert_eq!(data.len(), n);
            fayde_fits::Image {
                width,
                height,
                data,
                header: Header::default(),
                hdu: 0,
            }
        }
        _ => return Err("give an image path or image data".into()),
    };
    if let Some(h) = header {
        image.header = h.to_header()?;
    }
    Ok(image)
}

#[pyfunction]
#[pyo3(signature = (path, data, width, height, options_json))]
fn detect(
    py: Python<'_>,
    path: Option<String>,
    data: Option<&[u8]>,
    width: usize,
    height: usize,
    options_json: &str,
) -> PyResult<String> {
    let given: serde_json::Map<String, Value> = serde_json::from_str(options_json)
        .map_err(|e| PyValueError::new_err(format!("options: {e}")))?;
    const ALLOWED: &[&str] = &[
        "header",
        "fwhm",
        "detect_threshold",
        "saturation",
        "gain",
        "max_sources",
        "trail_angle",
        "no_trails",
        "instrument",
        "instrument_path",
        "epoch",
    ];
    if let Some(k) = given.keys().find(|k| !ALLOWED.contains(&k.as_str())) {
        return Err(PyValueError::new_err(format!(
            "detect() does not take {k}: its options are {}",
            ALLOWED.join(", ")
        )));
    }
    let o: Opts = serde_json::from_value(Value::Object(given))
        .map_err(|e| PyValueError::new_err(format!("options: {e}")))?;
    let image =
        load_image(path, data, width, height, o.header.as_ref()).map_err(PyValueError::new_err)?;
    let profile = instrument(&o).map_err(PyValueError::new_err)?;
    let opts = o.detect_options(profile.as_ref());
    let (_, report) = py
        .detach(|| fayde_api::detect_sources(&image, &opts))
        .map_err(PyValueError::new_err)?;
    serde_json::to_string(&report).map_err(|e| PyRuntimeError::new_err(e.to_string()))
}

fn sources(
    x: Vec<f64>,
    y: Vec<f64>,
    flux: Option<Vec<f64>>,
    sigma_px: Option<Vec<f64>>,
    p_star: Option<Vec<f64>>,
    truncated: Option<Vec<bool>>,
    origin: u8,
) -> Result<Vec<Source>, String> {
    let n = x.len();
    if y.len() != n {
        return Err(format!("x has {n} values, y has {}", y.len()));
    }
    let check = |name: &str, len: Option<usize>| match len {
        Some(l) if l != n => Err(format!("{name} has {l} values, x has {n}")),
        _ => Ok(()),
    };
    check("flux", flux.as_ref().map(Vec::len))?;
    check("sigma_px", sigma_px.as_ref().map(Vec::len))?;
    check("p_star", p_star.as_ref().map(Vec::len))?;
    check("truncated", truncated.as_ref().map(Vec::len))?;
    let convention = match origin {
        0 => PixelConvention::ZeroBased,
        1 => PixelConvention::Fits,
        o => return Err(format!("origin must be 0 or 1, not {o}")),
    };
    let opt = |v: &Option<Vec<f64>>, i: usize| v.as_ref().map(|v| v[i]).filter(|v| v.is_finite());
    Ok((0..n)
        .map(|i| {
            let p = convention.to_internal(x[i], y[i]);
            let mut s = Source::at(p.x, p.y);
            s.flux = opt(&flux, i);
            s.sigma_px = opt(&sigma_px, i).filter(|v| *v > 0.0);
            s.p_star = opt(&p_star, i).filter(|v| (0.0..=1.0).contains(v));
            s.truncated = truncated.as_ref().is_some_and(|t| t[i]);
            s
        })
        .collect())
}

fn instrument(o: &Opts) -> Result<Option<InstrumentProfile>, String> {
    Ok(match (&o.instrument, &o.instrument_path) {
        (Some(_), Some(_)) => return Err("give instrument or instrument_path, not both".into()),
        (Some(v), None) => {
            Some(InstrumentProfile::from_json(&v.to_string()).map_err(|e| e.to_string())?)
        }
        (None, Some(p)) => Some(InstrumentProfile::load(p).map_err(|e| e.to_string())?),
        (None, None) => None,
    })
}

fn request_options(o: &Opts) -> Result<RequestOptions, String> {
    let instrument = instrument(o)?;
    let deadline = o
        .deadline
        .map(|s| {
            Duration::try_from_secs_f64(s)
                .map_err(|_| format!("deadline: {s} is not a valid number of seconds"))
        })
        .transpose()?;
    Ok(RequestOptions {
        width: o.width,
        height: o.height,
        ra: o.ra,
        dec: o.dec,
        radius: o.radius,
        pointing_sigma: o.pointing_sigma,
        scale: o.scale,
        scale_sigma: o.scale_sigma,
        roll: o.roll,
        roll_sigma: o.roll_sigma,
        roll_max: o.roll_max,
        parity: o.parity.clone(),
        trail_length: o.trail_length,
        trail_angle: o.trail_angle,
        epoch: o.epoch,
        deadline,
        max_sip_order: o.max_sip_order,
        pixel_error: o.pixel_error,
        accept_log_odds: o.accept_log_odds,
        max_hypotheses: o.max_hypotheses,
        no_priors: o.no_priors,
        no_pointing: o.no_pointing,
        no_header_wcs: o.no_header_wcs,
        search_outside_pointing: o.search_outside_pointing,
        relax_priors_on_failure: o.relax_priors_on_failure,
        header: o.header.as_ref().map(HeaderIn::to_header).transpose()?,
        instrument,
        previous: match (&o.previous_wcs, &o.previous_header) {
            (None, None) => None,
            (None, Some(_)) => return Err("previous_header goes with previous_wcs".into()),
            (Some(w), h) => Some(PreviousFrame {
                wcs: w.to_header()?,
                header: h.as_ref().map(HeaderIn::to_header).transpose()?,
            }),
        },
    })
}

#[pyclass(frozen, module = "fayde._native")]
struct Solver {
    inner: ApiSolver,
}

#[pymethods]
impl Solver {
    #[new]
    #[pyo3(signature = (catalog, indexes = Vec::new(), data_indexes = false))]
    fn new(
        py: Python<'_>,
        catalog: String,
        indexes: Vec<String>,
        data_indexes: bool,
    ) -> PyResult<Self> {
        let inner = py
            .detach(|| ApiSolver::open_with_data(&catalog, &indexes, data_indexes))
            .map_err(PyValueError::new_err)?;
        Ok(Self { inner })
    }

    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (mode, x, y, flux, sigma_px, p_star, truncated, options_json))]
    fn run(
        &self,
        py: Python<'_>,
        mode: &str,
        x: Vec<f64>,
        y: Vec<f64>,
        flux: Option<Vec<f64>>,
        sigma_px: Option<Vec<f64>>,
        p_star: Option<Vec<f64>>,
        truncated: Option<Vec<bool>>,
        options_json: &str,
    ) -> PyResult<(String, bool)> {
        let o: Opts = serde_json::from_str(options_json)
            .map_err(|e| PyValueError::new_err(format!("options: {e}")))?;
        if o.has_detect_options() {
            return Err(PyValueError::new_err(
                "fwhm, detect_threshold, saturation, gain and max_sources apply to images",
            ));
        }
        let src = sources(x, y, flux, sigma_px, p_star, truncated, o.origin)
            .map_err(PyValueError::new_err)?;
        let opts = request_options(&o).map_err(PyValueError::new_err)?;
        let operation = operation(mode, &o)?;
        let built = build_request(src, (None, None), &opts).map_err(PyValueError::new_err)?;
        encode_report(py.detach(|| self.inner.run(&built, &operation)))
    }

    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (mode, path, data, width, height, options_json))]
    fn run_image(
        &self,
        py: Python<'_>,
        mode: &str,
        path: Option<String>,
        data: Option<&[u8]>,
        width: usize,
        height: usize,
        options_json: &str,
    ) -> PyResult<(String, bool)> {
        let o: Opts = serde_json::from_str(options_json)
            .map_err(|e| PyValueError::new_err(format!("options: {e}")))?;
        let image = load_image(path, data, width, height, o.header.as_ref())
            .map_err(PyValueError::new_err)?;
        let opts = request_options(&o).map_err(PyValueError::new_err)?;
        let detect = o.detect_options(opts.instrument.as_ref());
        let prepared = py
            .detach(|| PreparedImage::new(image, opts, detect))
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        let operation = operation(mode, &o)?;
        let (_, report) = py
            .detach(|| prepared.run(&self.inner, &operation))
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        encode_report(report)
    }

    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (x, y, sigma_px, ra, dec, sigma_arcsec, options_json))]
    fn at(
        &self,
        py: Python<'_>,
        x: Vec<f64>,
        y: Vec<f64>,
        sigma_px: Option<Vec<f64>>,
        ra: Vec<f64>,
        dec: Vec<f64>,
        sigma_arcsec: Option<Vec<f64>>,
        options_json: &str,
    ) -> PyResult<(String, bool)> {
        let o: Opts = serde_json::from_str(options_json)
            .map_err(|e| PyValueError::new_err(format!("options: {e}")))?;
        let err = |m: &str| PyValueError::new_err(m.to_string());
        let convention = match o.origin {
            0 => PixelConvention::ZeroBased,
            1 => PixelConvention::Fits,
            v => return Err(err(&format!("origin must be 0 or 1, not {v}"))),
        };
        if x.len() != y.len() || ra.len() != dec.len() {
            return Err(err("x/y and ra/dec must have equal lengths"));
        }
        let len_ok = |v: &Option<Vec<f64>>, n: usize| v.as_ref().is_none_or(|v| v.len() == n);
        if !len_ok(&sigma_px, x.len()) || !len_ok(&sigma_arcsec, ra.len()) {
            return Err(err("sigma_px / sigma_arcsec must match their positions"));
        }
        let sig = |v: &Option<Vec<f64>>, i: usize| v.as_ref().map(|v| v[i]).filter(|v| !v.is_nan());
        let mut positions = Vec::with_capacity(x.len() + ra.len());
        for i in 0..x.len() {
            positions.push(AtPosition::Pixel(
                convention.to_internal(x[i], y[i]),
                sig(&sigma_px, i),
            ));
        }
        for i in 0..ra.len() {
            let sky = SkyPos::from_degrees(ra[i], dec[i])
                .ok_or_else(|| err(&format!("bad sky position ({}, {})", ra[i], dec[i])))?;
            positions.push(AtPosition::Sky(sky, sig(&sigma_arcsec, i)));
        }
        let wcs = match &o.wcs {
            Some(w) => {
                let h = w.to_header().map_err(|e| err(&e))?;
                Wcs::from_header(&h).map_err(|e| err(&format!("wcs: {e}")))?
            }
            None => return Err(err("stars_at needs wcs")),
        };
        if o.previous_wcs.is_some() || o.previous_header.is_some() {
            return Err(err("previous_wcs and previous_header are solve options"));
        }
        let opts = request_options(&o).map_err(|e| err(&e))?;
        let at = AtCheck {
            wcs_sigma_arcsec: o.wcs_sigma_arcsec,
            search_radius_arcsec: o.search_radius_arcsec,
            max_stars: o.max_stars,
        };
        let report = py.detach(|| self.inner.check_at(&wcs, &positions, &opts, &at));
        let text = serde_json::to_string(&report.json)
            .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
        Ok((text, report.error))
    }
}

fn operation(mode: &str, o: &Opts) -> PyResult<Operation> {
    let op = match (&o.wcs, mode) {
        (Some(w), "verify" | "refit") => {
            let h = w.to_header().map_err(PyValueError::new_err)?;
            let wcs =
                Wcs::from_header(&h).map_err(|e| PyValueError::new_err(format!("wcs: {e}")))?;
            if mode == "verify" {
                Operation::Verify(wcs)
            } else {
                Operation::Refit(wcs)
            }
        }
        (None, "verify" | "refit") => {
            return Err(PyValueError::new_err(format!("{mode} needs wcs")))
        }
        (Some(_), _) => return Err(PyValueError::new_err("wcs is for verify and refit")),
        (None, "solve") => Operation::Solve,
        (None, _) => return Err(PyValueError::new_err(format!("unknown mode {mode}"))),
    };
    if mode != "solve" && (o.previous_wcs.is_some() || o.previous_header.is_some()) {
        return Err(PyValueError::new_err(
            "previous_wcs and previous_header are solve options",
        ));
    }
    if o.wcs_sigma_arcsec.is_some() || o.search_radius_arcsec.is_some() || o.max_stars.is_some() {
        return Err(PyValueError::new_err(
            "wcs_sigma_arcsec, search_radius_arcsec and max_stars are stars_at options",
        ));
    }
    Ok(op)
}

fn encode_report(report: Report) -> PyResult<(String, bool)> {
    let text =
        serde_json::to_string(&report.json).map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    Ok((text, report.error))
}

/// The data folder (`FAYDE_DATA`, else the platform default), or `None` when it can't be known.
#[pyfunction]
fn data_dir() -> Option<String> {
    fayde_api::data::data_dir().map(|d| d.path.to_string_lossy().into_owned())
}

/// The catalogue a solve uses from the data folder, or `None` when the folder holds none.
#[pyfunction]
fn data_catalog() -> PyResult<Option<String>> {
    let Some(dir) = fayde_api::data::data_dir() else {
        return Ok(None);
    };
    fayde_api::data::default_catalog(&dir.path)
        .map(|p| p.map(|p| p.to_string_lossy().into_owned()))
        .map_err(PyValueError::new_err)
}

#[pyfunction]
fn cli_main(py: Python<'_>, args: Vec<String>) -> u8 {
    py.detach(|| fayde_cli::run(&args))
}

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Solver>()?;
    m.add_function(wrap_pyfunction!(detect, m)?)?;
    m.add_function(wrap_pyfunction!(cli_main, m)?)?;
    m.add_function(wrap_pyfunction!(data_dir, m)?)?;
    m.add_function(wrap_pyfunction!(data_catalog, m)?)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add("commit", fayde_api::commit())?;
    Ok(())
}
