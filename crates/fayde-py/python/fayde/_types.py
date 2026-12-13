"""Types of the reports `fayde.Solver` returns (the CLI's JSON reports).

Every report is a plain ``dict``; these ``TypedDict`` classes describe its keys for type
checkers. ``total=False``: which keys are present depends on the outcome (solved, abstained,
error) and the command. Pixel fields are FITS 1-based.
"""

from __future__ import annotations

from typing import Any, Dict, List, Literal, Optional, Tuple, TypedDict


class Stage(TypedDict):
    """One stage of the search."""

    stage: str
    hypotheses: int
    seconds: float
    outcome: str


class OriginalTrail(TypedDict):
    length_px: float
    flux: float


class _PairMeasurements(TypedDict, total=False):
    original_trail: OriginalTrail


class Pair(_PairMeasurements):
    """A matched source and catalogue star."""

    source: int
    x: float
    y: float
    star_id: int
    ra_deg: float
    dec_deg: float
    mag: Optional[float]
    predicted_x: float
    predicted_y: float
    residual_px: Tuple[float, float]
    inlier_prob: float


class Covariance(TypedDict):
    """Fit covariance, per tangent-plane axis, rad², over monomials of (u/norm, v/norm)."""

    terms: List[Tuple[int, int]]
    matrix_rad2: List[float]
    norm_px: float
    crpix_fits: Tuple[float, float]


class FaydeIdentity(TypedDict):
    """Identifies the Fayde build by version and commit. The commit can be ``"unknown"``."""

    version: str
    commit: str


class CatalogIdentity(TypedDict):
    """The selected catalog and its reference epoch, such as J2016.0 or 'per star'.

    ``solve_epoch_julian_year`` gives the requested or inferred epoch as a Julian year.
    It is ``None`` when the report has no solve epoch.
    """

    name: str
    release: str
    location: str
    fingerprint: Optional[str]
    reference_epoch: str
    solve_epoch_julian_year: Optional[float]


class IndexIdentity(TypedDict):
    """Describes a pattern index loaded for the solve.

    It gives the path, content hash, field of view in degrees, star and pattern counts,
    and epoch of the indexed star positions.
    """

    path: str
    content_hash: str
    fov_deg: float
    stars: int
    patterns: int
    epoch_year: float


class Identity(TypedDict):
    """What produced a report."""

    fayde: FaydeIdentity
    catalog: CatalogIdentity
    indexes: List[IndexIdentity]


class Report(TypedDict, total=False):
    """`solve`, `refit` and `verify` reports."""

    solved: bool
    error: bool
    reason: str
    warnings: List[str]
    method: str
    crval_deg: Tuple[float, float]
    pixel_scale_arcsec: float
    roll_deg: float
    sip_order: int
    parity: str
    centre_sigma_arcsec: float
    worst_sigma_arcsec: float
    loo_rms_px: Optional[float]
    log_odds: float
    nfa: float
    hypotheses_tested: int
    matches: int
    rms_px: float
    error_scale: float
    index_hash: Optional[str]
    seconds: float
    prior_violated: bool
    violated_priors: List[str]
    solved_by_stage: Optional[str]
    relaxed_priors: bool
    search: List[Stage]
    wcs_cards: List[str]
    covariance: Covariance
    pairs: List[Pair]
    best_log_odds: Optional[float]
    accepted: bool
    threshold: float
    confident_matches: int
    references: int
    sources: int
    detection: ImageDetection
    priors: Dict[str, Any]
    identity: Identity
    retried_as_points: Dict[str, Any]
    retried_with_wider_filter: Dict[str, Any]
    retried_after_clipping: Dict[str, Any]
    retried_with_trail_prior: Dict[str, Any]
    retried_with_masked_trails: Dict[str, Any]


class AtStar(TypedDict):
    """Describes a nearby catalog star at the query epoch (J2000.0 by default).

    ``separation_arcsec`` gives the angular distance from your position. ``sigma_arcsec``
    gives the combined 1σ position, catalog, and WCS uncertainty per axis in arcseconds.
    ``p_consistent`` is the probability of an offset at least this large if the star is
    at your position. ``p_chance`` estimates the probability of finding a star within this
    distance by chance, given the star density in the search cone.
    """

    star_id: int
    ra_deg: float
    dec_deg: float
    mag: Optional[float]
    pixel: Optional[Tuple[float, float]]
    separation_arcsec: float
    sigma_arcsec: float
    p_consistent: float
    p_chance: float


class AtPosition(TypedDict):
    """Gives your sky position in degrees and its 1-based pixel coordinates when the WCS can map it.

    ``position_sigma_arcsec`` gives the 1σ uncertainty of your input position in arcseconds.
    The stars are listed nearest first. ``consistent`` is true if the nearest star's
    ``p_consistent`` is at least 0.0027.
    """

    index: int
    ra_deg: float
    dec_deg: float
    pixel: Optional[Tuple[float, float]]
    position_sigma_arcsec: float
    consistent: bool
    stars: List[AtStar]


class AtReport(TypedDict, total=False):
    """`stars_at` report."""

    positions: List[AtPosition]
    consistent: int
    consistent_p: float
    options: Dict[str, Any]
    identity: Identity
    error: bool
    reason: str


class _CorrectedSource(TypedDict, total=False):
    charge_transfer_px: float


class DetectedSource(_CorrectedSource):
    """A detection reported by :func:`fayde.detect` (FITS 1-based pixels).

    The detection's class is under the key ``"class"`` (a Python keyword, so not declared
    here): ``"star"``, ``"saturated"`` or ``"extended"`` for sources, ``"sharp"`` (a hot pixel
    or cosmic-ray hit), ``"streak"`` or ``"point"`` (point-like in a frame whose stars are
    trails: the tracked object) for rejected detections.
    """

    x: float
    y: float
    sigma_px: float
    sigma_along_px: float
    sigma_across_px: float
    flux: float
    snr: float
    p_star: float
    fwhm: float
    sigma_major_px: Optional[float]
    sigma_minor_px: float
    theta_deg: float
    streak: Optional[int]
    truncated: bool
    saturated: bool


class DetectedStreak(TypedDict):
    """A traced streak. Ends are FITS 1-based pixels."""

    x0: float
    y0: float
    x1: float
    y1: float
    length_px: float
    angle_deg: float
    width_sigma_px: float
    flux: float
    snr: float
    coverage: float
    touches_edge: bool
    cosmic_ray: bool
    photometry_masked: bool


class DetectShape(TypedDict):
    """A trail direction and length from one of the census's two estimates."""

    angle_deg: float
    length_px: float


class DetectCensus(TypedDict):
    """Why a frame's stars were taken as points or trails."""

    reason: str
    votes: int
    mode_votes: int
    mode_share: float
    second_share: float
    elongated_share: float
    shapes: Optional[DetectShape]
    autocovariance: Optional[DetectShape]
    regions: int
    region_angle_deviation_deg: float
    region_length_deviation: float


class DetectTrail(TypedDict):
    """The trail every star of the frame shares."""

    length_px: float
    angle_deg: float
    width_sigma_px: float
    sigma_length_px: float
    sigma_angle_deg: float
    fitted: int


class DetectChargeTransfer(TypedDict):
    """The charge-transfer smear taken out of the stars' positions."""

    axis: str
    readout_edge: str
    shift_px: float
    epoch: Optional[float]
    flux_ref: float
    moved: int
    max_px: float


class DetectPattern(TypedDict):
    """The periodic background pattern subtracted before detection."""

    frequencies: List[List[float]]
    rms: float
    amplitude: List[float]
    tiles: int
    tiles_skipped: int


class DetectImage(TypedDict):
    """Gives the image width and height in pixels.

    For a FITS path, ``hdu`` is the zero-based index of the selected header/data unit.
    For an array or an HDU passed directly, ``hdu`` is 0.
    """

    width: int
    height: int
    hdu: int


class DetectKernel(TypedDict):
    """Empirical template measurements, in input pixels."""

    width_px: int
    height_px: int
    stacked: int
    path_length_px: float
    bend_px: float
    regions: int


class _DetectionSummary(TypedDict, total=False):
    image: DetectImage
    fwhm_px: float
    fwhm_estimated: bool
    background: float
    noise: float
    threshold_sigma: float
    saturation: Optional[float]
    gain: Optional[float]
    count: int
    classes: Dict[str, int]
    rejected_narrow: int
    bin: int
    kernel_sigma_px: float
    passes: int
    undefined_pixels: int
    seconds: float
    streaks: List[DetectedStreak]
    mode: Literal["points", "trails", "kernel", "refused"]
    census: DetectCensus
    kernel: Optional[DetectKernel]
    charge_transfer: Optional[DetectChargeTransfer]
    periodic_pattern: Optional[DetectPattern]
    warnings: List[str]


class SuppliedTrail(TypedDict):
    length_px: float
    angle_deg: float
    fitted: Literal[0]
    origin: Literal["supplied"]


class TrailSummary(TypedDict):
    length_px: float
    measured: int


class ImageDetection(_DetectionSummary, total=False):
    trail: Optional[DetectTrail | SuppliedTrail]
    original_trail: TrailSummary
    recentered_trails: int
    masked_pixels: int
    fit_source_limit: int


class DetectReport(_DetectionSummary, total=False):
    """:func:`fayde.detect` report."""

    trail: Optional[DetectTrail]
    sources: List[DetectedSource]
    rejected: List[DetectedSource]
