"""Tests of the Python bindings.

Project a fixed star table through a known TAN WCS. With the UCAC4 zones and oracle
available, run the same cases against that catalog too.
"""

import json
import math
import os
import pathlib
import random
import threading

import pytest

import fayde

REPO = pathlib.Path(__file__).resolve().parents[3]
UCAC4 = pathlib.Path(os.environ.get("FAYDE_UCAC4_DIR", REPO / "data" / "ucac4"))
ORACLE = UCAC4 / "ucac4_oracle.json"

CRVAL = (150.0, 2.0)
SCALE = 1.5
ROLL = 20.0
SIZE = 700


def tan_project(ra, dec):
    """Pixel (0-based) of (ra, dec) for the true WCS: CRPIX at the frame centre, parity
    negative (north up, east left before roll)."""
    a0, d0 = map(math.radians, CRVAL)
    a, d = math.radians(ra), math.radians(dec)
    cosc = math.sin(d0) * math.sin(d) + math.cos(d0) * math.cos(d) * math.cos(a - a0)
    xi = math.cos(d) * math.sin(a - a0) / cosc
    eta = (math.cos(d0) * math.sin(d) - math.sin(d0) * math.cos(d) * math.cos(a - a0)) / cosc
    xi, eta = math.degrees(xi) * 3600 / SCALE, math.degrees(eta) * 3600 / SCALE
    r = math.radians(ROLL)
    u = -xi * math.cos(r) + eta * math.sin(r)
    v = xi * math.sin(r) + eta * math.cos(r)
    c = (SIZE - 1) / 2
    return c + u, c + v


@pytest.fixture(scope="module", params=["table"] + (["UCAC4"] if ORACLE.is_file() else []))
def catalog(request, tmp_path_factory):
    if request.param == "UCAC4":
        cones = json.loads(ORACLE.read_text())["cones"]
        return UCAC4, next(c for c in cones if c["name"] == "z461_j2000")["stars"]
    return synthetic_catalog(tmp_path_factory.mktemp("sky"))


def synthetic_catalog(folder):
    rng = random.Random(7)
    stars = [
        dict(ra_deg=150 + rng.uniform(-0.2, 0.2), dec_deg=2 + rng.uniform(-0.2, 0.2),
             mag=rng.uniform(9, 13))
        for _ in range(160)
    ]
    path = folder / "stars.csv"
    path.write_text("ra,dec,mag,epoch\n" + "".join(
        f"{s['ra_deg']},{s['dec_deg']},{s['mag']},2016\n" for s in stars
    ))
    return path, stars


@pytest.fixture(scope="module")
def frame(catalog):
    return project_frame(catalog)


def project_frame(catalog):
    _, stars = catalog
    stars = sorted(stars, key=lambda s: s["mag"] if s["mag"] is not None else 99)
    xs, ys, flux = [], [], []
    for s in stars:
        x, y = tan_project(s["ra_deg"], s["dec_deg"])
        if 5 < x < SIZE - 5 and 5 < y < SIZE - 5:
            xs.append(x)
            ys.append(y)
            flux.append(10 ** (-0.4 * (s["mag"] or 16)))
        if len(xs) == 60:
            break
    assert len(xs) >= 30
    return xs, ys, flux


@pytest.fixture(scope="module")
def solver(catalog):
    return fayde.Solver(catalog[0])


PRIORS = dict(
    width=SIZE,
    height=SIZE,
    ra=CRVAL[0] + 0.03,
    dec=CRVAL[1] - 0.02,
    radius=0.1,
    scale=SCALE,
    epoch=2000.0,
    deadline=20.0,
)


def test_solves_and_reports_like_the_cli(solver, frame, catalog):
    x, y, flux = frame
    r = solver.solve(x, y, flux=flux, **PRIORS)
    assert r["solved"], r.get("reason")
    ra, dec = r["crval_deg"]
    assert abs(r["pixel_scale_arcsec"] - SCALE) / SCALE < 1e-3
    for k in ("log_odds", "nfa", "search", "violated_priors", "solved_by_stage", "identity",
              "pairs", "wcs_cards", "covariance", "priors"):
        assert k in r, k
    identity = r["identity"]["catalog"]
    if catalog[0] == UCAC4:
        assert identity["name"] == "UCAC4"
        assert identity["reference_epoch"] == "J2000.0"
    else:
        assert identity["name"] == "stars"
        assert identity["reference_epoch"] == "J2016.0"
        assert identity["fingerprint"]
    assert r["matches"] >= 30
    p = r["pairs"][0]
    assert abs(p["x"] - 1 - x[p["source"]]) < 1e-9
    assert math.hypot((ra - CRVAL[0]) * math.cos(math.radians(dec)), dec - CRVAL[1]) < 0.3


def test_verify_and_refit_take_cards_or_a_dict(solver, frame):
    x, y, flux = frame
    r = solver.solve(x, y, flux=flux, **PRIORS)
    cards = r["wcs_cards"]
    v = solver.verify(x, y, cards, width=SIZE, height=SIZE, epoch=2000.0)
    assert v["accepted"] and v["confident_matches"] >= 30
    as_dict = {}
    for card in cards:
        key, _, rest = card.partition("=")
        val = rest.split("/")[0].strip().strip("'").strip()
        try:
            as_dict[key.strip()] = float(val) if "." in val or "E" in val else int(val)
        except ValueError:
            as_dict[key.strip()] = val
    f = solver.refit(x, y, as_dict, width=SIZE, height=SIZE, epoch=2000.0)
    assert f["solved"]
    assert abs(f["pixel_scale_arcsec"] - r["pixel_scale_arcsec"]) < 1e-6


def test_numpy_arrays_and_origin(solver, frame):
    np = pytest.importorskip("numpy")
    x, y, flux = frame
    a = solver.solve(np.asarray(x), np.asarray(y), flux=np.asarray(flux), **PRIORS)
    b = solver.solve(np.asarray(x) + 1, np.asarray(y) + 1, flux=flux, origin=1, **PRIORS)
    assert a["solved"] and b["solved"]
    assert a["crval_deg"] == pytest.approx(b["crval_deg"], abs=1e-9)


def test_threads_share_one_solver(solver, frame):
    x, y, flux = frame
    out = []
    ts = [threading.Thread(target=lambda: out.append(solver.solve(x, y, flux=flux, **PRIORS)))
          for _ in range(4)]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    assert len(out) == 4 and all(r["solved"] for r in out)
    assert len({tuple(r["crval_deg"]) for r in out}) == 1


def test_abstains_on_noise(solver):
    rng = random.Random(1)
    x = [rng.uniform(0, SIZE) for _ in range(40)]
    y = [rng.uniform(0, SIZE) for _ in range(40)]
    r = solver.solve(x, y, **dict(PRIORS, deadline=2.0))
    assert not r["solved"]
    assert "reason" in r and "hypotheses_tested" in r and "search" in r


def test_bad_options_are_errors(solver, frame):
    x, y, _ = frame
    with pytest.raises(ValueError, match="raduis"):
        solver.solve(x, y, raduis=1.0, **PRIORS)
    with pytest.raises(ValueError, match="y has"):
        solver.solve(x, y[:-1], **PRIORS)
    with pytest.raises(ValueError, match="flux has"):
        solver.solve(x, y, flux=[1.0], **PRIORS)
    with pytest.raises(ValueError, match="ra and dec"):
        solver.solve(x, y, **dict(PRIORS, dec=None))
    with pytest.raises(ValueError, match="image size"):
        solver.solve(x, y, ra=150.0, dec=2.0)
    with pytest.raises(ValueError):
        solver.solve(x, y, **dict(PRIORS, deadline=float("nan")))


def test_solver_errors_raise_with_the_report(solver, frame):
    x, y, _ = frame
    with pytest.raises(fayde.FaydeError) as e:
        solver.solve(x, y, **dict(PRIORS, pixel_error=-1.0))
    assert e.value.report["error"] is True
    assert "identity" in e.value.report


def test_header_and_instrument_profile(solver, frame):
    x, y, flux = frame
    header = {"CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN", "CRVAL1": CRVAL[0],
              "CRVAL2": CRVAL[1], "IMAGEW": SIZE, "IMAGEH": SIZE,
              "EPOCH": 2000.0}
    profile = {"name": "test camera", "scale_arcsec": SCALE, "scale_sigma_arcsec": 0.003,
               "parity": "negative"}
    r = solver.solve(x, y, flux=flux, header=header, instrument=profile, epoch=2000.0,
                     radius=0.1, deadline=20.0)
    assert r["solved"], r.get("reason")
    assert r["priors"]["instrument"] == "test camera"
    assert r["priors"]["pointing"]["origin"].startswith("CRVAL")
    assert r["priors"]["scale"]["origin"] == "instrument profile"


def test_header_wcs_can_be_left_unread_and_a_profile_gives_the_pointing_error(solver, frame):
    x, y, flux = frame
    header = {"CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN", "CRVAL1": CRVAL[0] + 40.0,
              "CRVAL2": CRVAL[1], "RA": CRVAL[0] + 0.01, "DEC": CRVAL[1] - 0.01,
              "IMAGEW": SIZE, "IMAGEH": SIZE}
    profile = {"name": "test camera", "scale_arcsec": SCALE, "scale_sigma_arcsec": 0.003,
               "parity": "negative", "pointing_sigma_deg": 0.02, "pointing_radius_deg": 0.15}
    r = solver.solve(x, y, flux=flux, header=header, instrument=profile, epoch=2000.0,
                     no_header_wcs=True, deadline=20.0)
    assert r["solved"], r.get("reason")
    assert r["priors"]["pointing"]["origin"] == "RA/DEC"
    assert r["priors"]["pointing"]["sigma_deg"] == 0.02
    assert r["priors"]["pointing"]["radius_deg"] == 0.15
    assert r["search"][0]["stage"] == "pair seeds r<0.06°"
    r = solver.solve(x, y, flux=flux, header=header, instrument={**profile, "header_wcs": False},
                     epoch=2000.0, deadline=20.0)
    assert r["solved"] and r["priors"]["pointing"]["origin"] == "RA/DEC"
    r = solver.solve(x, y, flux=flux, header=header, instrument=profile, epoch=2000.0,
                     deadline=20.0)
    assert not r["solved"] and r["priors"]["pointing"]["origin"].startswith("CRVAL")


def test_optional_columns_follow_the_source_list_rules(solver, frame):
    np = pytest.importorskip("numpy")
    x, y, flux = frame
    base = solver.solve(x, y, flux=flux, **PRIORS)
    n = len(x)
    for kw in (dict(sigma_px=[0.0] * n), dict(sigma_px=[math.inf] * n),
               dict(p_star=[-1.0] * n), dict(p_star=[math.nan] * n)):
        r = solver.solve(x, y, flux=flux, **kw, **PRIORS)
        assert r["log_odds"] == base["log_odds"], kw
    masked = np.ma.masked_array(np.full(n, 0.5), mask=np.ones(n, bool))
    r = solver.solve(x, y, flux=flux, sigma_px=masked, **PRIORS)
    assert r["log_odds"] == base["log_odds"]


def test_bad_columns_are_errors(solver, frame):
    np = pytest.importorskip("numpy")
    x, y, _ = frame
    n = len(x)
    with pytest.raises(ValueError, match="truncated"):
        solver.solve(x, y, truncated=[math.nan] * n, **PRIORS)
    with pytest.raises(ValueError, match="one-dimensional"):
        solver.solve(x, y, truncated=np.zeros((n, 1), bool), **PRIORS)
    with pytest.raises(ValueError, match="one-dimensional"):
        solver.solve(np.asarray(x)[:, None], y, **PRIORS)
    r = solver.solve(x, y, truncated=np.zeros(n, int), **PRIORS)
    assert r["priors"]["truncated_sources"] == 0


def test_long_header_keywords(solver, frame):
    x, y, flux = frame
    profile = {"scale_arcsec": SCALE, "scale_sigma_arcsec": 0.003, "parity": "negative",
               "roll": {"keyword": "DETECTOR_ROLL", "offset_deg": 0.0, "sign": 1.0,
                        "sigma_deg": 0.5, "max_dev_deg": 3.0}}
    r = solver.solve(x, y, flux=flux, instrument=profile, header={"DETECTOR_ROLL": 20.0},
                     **PRIORS)
    assert r["priors"]["roll"] is not None


def test_solver_keeps_working_after_chdir(frame, tmp_path, monkeypatch, catalog):
    x, y, flux = frame
    monkeypatch.chdir(catalog[0].parent)
    s = fayde.Solver(catalog[0].name)
    monkeypatch.chdir(tmp_path)
    assert s.solve(x, y, flux=flux, **PRIORS)["solved"]


def test_stars_at(solver, frame):
    x, y, flux = frame
    r = solver.solve(x, y, flux=flux, **PRIORS)
    cards = r["wcs_cards"]
    at = solver.stars_at(cards, x[:10], y[:10], epoch=2000.0, pixel_error=0.5,
                         wcs_sigma_arcsec=r["worst_sigma_arcsec"])
    assert len(at["positions"]) == 10
    assert at["consistent"] == 10, [p["stars"][:1] for p in at["positions"]]
    p0 = at["positions"][0]
    assert abs(p0["pixel"][0] - 1 - x[0]) < 1e-6
    assert p0["stars"][0]["p_consistent"] > 0.0027
    ra, dec = p0["ra_deg"], p0["dec_deg"] + 40 / 3600
    off = solver.stars_at(cards, ra=[ra], dec=[dec], epoch=2000.0, search_radius_arcsec=120)
    q = off["positions"][0]
    assert not q["consistent"]
    assert q["stars"] and q["stars"][0]["p_consistent"] < 0.0027
    with pytest.raises(ValueError, match="stars_at options"):
        solver.solve(x, y, max_stars=2, **PRIORS)


@pytest.mark.parametrize("with_trails", [False, True], ids=["points", "point-retry"])
def test_solve_image(solver, frame, with_trails):
    np = pytest.importorskip("numpy")
    x, y, flux = frame
    rng = np.random.default_rng(3)
    img = 500.0 + 5.0 * rng.standard_normal((SIZE, SIZE))
    yy, xx = np.mgrid[0:SIZE, 0:SIZE]
    sig = 2.5 / 2.3548
    for sx, sy, f in zip(x, y, flux):
        amp = 4e5 * f / max(flux)
        img += amp / (2 * math.pi * sig**2) * np.exp(-((xx - sx) ** 2 + (yy - sy) ** 2) / (2 * sig**2))
    if with_trails:
        spots = list(zip(x, y))
        for _ in range(80):
            for _ in range(100):
                sx, sy = rng.uniform(30, SIZE - 30, 2)
                if all(abs(sx - px) > 30 or abs(sy - py) > 10 for px, py in spots):
                    break
            else:
                pytest.fail("could not place a trail clear of the stars")
            spots.append((sx, sy))
            along = np.maximum(np.abs(xx - sx) - 12, 0)
            img += 2000 * np.exp(-((yy - sy) ** 2 + along**2) / (2 * 1.3**2))
    r = solver.solve_image(img, **PRIORS)
    assert r["solved"], r.get("reason")
    assert abs(r["pixel_scale_arcsec"] - SCALE) / SCALE < 1e-3
    assert r["detection"]["count"] >= 20
    assert "sources" not in r["detection"] and "rejected" not in r["detection"]
    assert r["detection"]["mode"] == "points"
    if with_trails:
        assert r["retried_as_points"]["solved"] is True
        assert any(stage["stage"].startswith("trails detection: ") for stage in r["search"])
        assert sum(stage["hypotheses"] for stage in r["search"]) == r["hypotheses_tested"]
        exhausted = solver.solve_image(img, **dict(PRIORS, max_hypotheses=1))
        assert exhausted["hypotheses_tested"] == 1
        assert "retried_as_points" not in exhausted
        assert r["retried_as_points"]["trails_census"]["mode_votes"] > 0
    else:
        assert "retried_as_points" not in r
        assert r["detection"]["streaks"] == []


def test_wider_filter_recovers_short_trails_within_the_search_budget(tmp_path):
    np = pytest.importorskip("numpy")
    catalog = synthetic_catalog(tmp_path)
    solver = fayde.Solver(catalog[0], indexes=[])
    x, y, flux = project_frame(catalog)
    img = 500.0 + 5.0 * np.random.default_rng(17).standard_normal((SIZE, SIZE))
    for sx, sy, f in zip(x, y, flux):
        a, b = int(sx), int(sy)
        patch = np.s_[max(0, b - 10):b + 11, max(0, a - 20):a + 21]
        yy, xx = np.mgrid[patch]
        along = np.maximum(abs(xx - sx) - 8, 0)
        img[patch] += 300 * f / max(flux) * np.exp(-(along**2 + (yy - sy)**2) / (2 * 0.9**2))

    r = solver.solve_image(img, **PRIORS)
    assert r["solved"] and r["retried_with_wider_filter"]["solved"]
    assert r["matches"] >= 40
    assert r["crval_deg"] == pytest.approx(CRVAL, abs=0.0001)
    assert r["pixel_scale_arcsec"] == pytest.approx(SCALE, abs=0.001)
    assert sum(s["hypotheses"] for s in r["search"]) == r["hypotheses_tested"]
    assert "retried_as_points" not in r

    for options in (dict(max_hypotheses=1), dict(deadline=1e-8), dict(no_trails=True),
                    dict(fwhm=2.1, ra=130)):
        limited = solver.solve_image(img, **dict(PRIORS, **options))
        assert not limited["solved"]
        assert "retried_with_wider_filter" not in limited

    missed = solver.solve_image(img, **dict(PRIORS, ra=130))
    assert not missed["solved"] and not missed["retried_with_wider_filter"]["solved"]
    assert any(s["stage"].startswith("wider filter retry: ") for s in missed["search"])


def test_image_retry_recovers_the_sky_under_bright_hits(tmp_path):
    np = pytest.importorskip("numpy")
    catalog = synthetic_catalog(tmp_path)
    solver = fayde.Solver(catalog[0], indexes=[])
    x, y, flux = project_frame(catalog)
    rng = np.random.default_rng(42)
    img = 500.0 + 25 * rng.standard_normal((SIZE, SIZE))
    # Project 40-pixel trails at an angle between two search directions.
    for sx, sy, f in zip(x, y, flux):
        ix, iy = int(sx), int(sy)
        patch = np.s_[max(0, iy - 20):iy + 21, max(0, ix - 32):ix + 33]
        yy, xx = np.mgrid[patch]
        dx, dy = xx - sx, yy - sy
        along = np.maximum(abs(dx * 0.8 + dy * 0.6) - 20, 0)
        across = dy * 0.8 - dx * 0.6
        img[patch] += (240 + 750 * f / max(flux)) * np.exp(
            -(along**2 + across**2) / (2 * 1.1**2)
        )
    yy, xx = np.mgrid[-2:3, -2:3]
    for _ in range(10_000):
        ix, iy = rng.integers(2, SIZE - 2, 2)
        dx, dy = rng.uniform(-0.5, 0.5, 2)
        img[iy - 2:iy + 3, ix - 2:ix + 3] += rng.uniform(500, 12000) * np.exp(
            -((xx - dx)**2 + (yy - dy)**2) / (2 * 0.55**2)
        )
    original = img.copy()
    r = solver.solve_image(img, **PRIORS)
    assert np.array_equal(img, original)
    assert r["solved"] and r["retried_after_clipping"]["solved"]
    assert r["retried_after_clipping"]["angle_deg"] == pytest.approx(35)
    assert r["retried_after_clipping"]["clipped_pixels"] > 10_000
    assert r["detection"]["mode"] == "trails"
    assert r["detection"]["recentered_trails"] >= 40
    assert r["rms_px"] < 1.0
    measured = [p["original_trail"] for p in r["pairs"] if "original_trail" in p]
    original_trail = r["detection"]["original_trail"]
    assert original_trail["measured"] == len(measured) >= 20
    assert original_trail["length_px"] == pytest.approx(np.median([p["length_px"] for p in measured]))
    # The synthetic profile has a flat segment and two half-Gaussian ends.
    sigma = 1.1
    assert original_trail["length_px"] == pytest.approx(40 + 2.355 * sigma, abs=2)
    ratios = []
    for pair in r["pairs"]:
        tx, ty = tan_project(pair["ra_deg"], pair["dec_deg"])
        dx, dy = pair["residual_px"]
        assert pair["x"] - dx == pytest.approx(tx + 1, abs=0.5)
        assert pair["y"] - dy == pytest.approx(ty + 1, abs=0.5)
        if "original_trail" in pair:
            j = np.argmin(np.hypot(np.array(x) - tx, np.array(y) - ty))
            area = math.sqrt(2 * math.pi) * sigma
            expected = (240 + 750 * flux[j] / max(flux)) * area * (40 + area)
            ratios.append(pair["original_trail"]["flux"] / expected)
    assert np.median(np.abs(np.array(ratios) - 1)) < 0.1
    assert r["matches"] >= 40
    assert r["crval_deg"] == pytest.approx(CRVAL, abs=0.0002)
    assert sum(s["hypotheses"] for s in r["search"]) == r["hypotheses_tested"]
    for options in (dict(no_trails=True), dict(fwhm=3), dict(max_hypotheses=1),
                    dict(deadline=0.0)):
        limited = solver.solve_image(img, **dict(PRIORS, **options))
        assert "retried_after_clipping" not in limited


@pytest.mark.parametrize("scene", ["faint", "clipped", "hits"])
def test_faint_trails_solve_with_supplied_motion(tmp_path, scene):
    np = pytest.importorskip("numpy")
    catalog = synthetic_catalog(tmp_path)
    solver = fayde.Solver(catalog[0], indexes=[])
    x, y, _ = project_frame(catalog)
    img = 500 + 25 * np.random.default_rng(82).standard_normal((SIZE, SIZE))
    amplitude = 25 if scene == "hits" else 37.5
    for sx, sy in zip(x, y):
        ix, iy = int(sx), int(sy)
        patch = np.s_[max(0, iy - 22):iy + 23, max(0, ix - 26):ix + 27]
        yy, xx = np.mgrid[patch]
        dx, dy = xx - sx, yy - sy
        along = np.maximum(abs(dx * 0.8 + dy * 0.6) - 20, 0)
        across = dy * 0.8 - dx * 0.6
        img[patch] += amplitude * np.exp(-(along**2 + across**2) / 2)
    if scene == "hits":
        hits = np.random.default_rng(331).random(img.shape) < 0.3
        img[hits] += 1500
    if scene == "clipped":
        img = np.maximum(img - 512.5, 0)
        assert np.count_nonzero(img) < img.size / 2
    original = img.copy()
    unassisted = solver.solve_image(img, **PRIORS)
    assert not unassisted["solved"] and "retried_with_trail_prior" not in unassisted
    assert "retried_with_masked_trails" not in unassisted
    motion = dict(PRIORS, trail_length=42, trail_angle=37)
    r = solver.solve_image(img, **motion)
    field = "retried_with_trail_prior"
    if scene == "hits":
        assert not r[field]["solved"]
        field = "retried_with_masked_trails"
        assert r[field]["masked_pixels"] == np.count_nonzero(hits)
        assert r["detection"]["masked_pixels"] == r[field]["masked_pixels"]
    else:
        assert "retried_with_masked_trails" not in r
    assert r["solved"] and r[field]["solved"]
    assert r["detection"]["trail"]["origin"] == "supplied"
    assert (r["detection"]["noise"] == 0) == (scene == "clipped")
    assert r["detection"]["count"] == r[field]["count"]
    assert r["matches"] >= 45 and r["rms_px"] < 2
    assert r["crval_deg"] == pytest.approx(CRVAL, abs=0.0002)
    assert sum(t["hypotheses"] for t in r["search"]) == r["hypotheses_tested"]
    assert np.array_equal(img, original)
    for options in (dict(no_trails=True), dict(fwhm=3), dict(max_sources=3),
                    dict(deadline=0.)):
        limited = solver.solve_image(img, **dict(motion, **options))
        assert "retried_with_trail_prior" not in limited
        assert "retried_with_masked_trails" not in limited
    limited = solver.solve_image(img, **dict(motion, max_hypotheses=1))
    assert limited["hypotheses_tested"] == 1
    assert "retried_with_masked_trails" not in limited
    assert ("retried_with_trail_prior" in limited) == (scene == "hits")
    assert limited["search"][-1]["outcome"] == "hypothesis limit"
    assert "hypothesis limit" in limited["reason"]
    if scene == "hits":
        assert "guided trail retry" in limited["reason"]
    wrong = solver.solve_image(img, **dict(motion, ra=CRVAL[0]+90))
    assert not wrong["solved"] and not wrong[field]["solved"]
    assert "no hypothesis passed verification" in wrong["reason"]
    assert ("masked trail retry" if scene == "hits" else "guided trail retry") in wrong["reason"]


def test_sequence_mode_from_a_previous_frame(solver, frame):
    x, y, flux = frame
    cards = solver.solve(x, y, flux=flux, **PRIORS)["wcs_cards"]
    # Keep the header shift but isolate the prediction from the catalog search.
    bare = dict(width=SIZE, height=SIZE, epoch=2000.0, deadline=20.0, no_pointing=True)
    r = solver.solve(x, y, flux=flux, **bare)
    assert not r["solved"] and r["reason"].startswith("nothing to search")
    header = {"RA": CRVAL[0], "DEC": CRVAL[1]}
    r = solver.solve(x, y, flux=flux, header=header, previous_wcs=cards,
                     previous_header=header, **bare)
    assert r["solved"], r.get("reason")
    assert r["method"] == "Sequence"
    assert r["solved_by_stage"] == "previous frame" and r["hypotheses_tested"] == 1
    assert r["priors"]["previous_frame"]["pointing_shift_deg"] == 0.0
    moved = {"RA": CRVAL[0] + 0.5, "DEC": CRVAL[1]}
    r = solver.solve(x, y, flux=flux, header=moved, previous_wcs=cards,
                     previous_header=header, **bare)
    assert not r["solved"]
    assert r["search"][0] == dict(r["search"][0], stage="previous frame", outcome="exhausted")
    assert r["reason"].startswith("the previous frame's WCS did not pass verification")
    with pytest.raises(ValueError, match="solve options"):
        solver.refit(x, y, cards, previous_wcs=cards, **bare)
    with pytest.raises(ValueError, match="previous_header goes with previous_wcs"):
        solver.solve(x, y, previous_header=header, **bare)
