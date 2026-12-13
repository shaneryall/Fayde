from copy import deepcopy
from pathlib import Path
import runpy

import pytest


benchmark = runpy.run_path(str(Path(__file__).resolve().parents[3] / "scripts/benchmark_images.py"))


def sample():
    return {
        "commit": "previous", "catalog": {"fingerprint": "a"}, "frames": 3,
        "frames_sha256": "b", "instrument_sha256": None, "deadline_seconds": 3., "seed": 1,
        "random_controls": 3, "random_solved": 0, "random_timeouts": 0, "image_timeouts": 0,
        "seconds_p95": 1.,
        "results": [
            {"solved": True, "rms_px": 2., "along_px": 1.},
            {"solved": True, "rms_px": 1., "along_px": None},
            {"solved": False, "rms_px": None, "along_px": None},
        ],
    }


def test_benchmark_detects_a_swap_even_when_solve_rate_is_unchanged():
    old = sample()
    new = deepcopy(old)
    new["results"][1:] = reversed(new["results"][1:])
    new["results"][0]["along_px"] = 1.2
    new.update(seconds_p95=1.26, random_solved=1, image_timeouts=1)
    result = benchmark["compare"](old, new, 0.25, 0.1)
    assert result["lost"] == [2] and result["gained"] == [3]
    assert set(result["failures"]) == {
        "lost solutions", "along_px", "seconds_p95", "random control solved", "image_timeouts",
    }
    assert result["paired_medians"]["rms_px"]["frames"] == 1
    assert not benchmark["compare"](old, old, 0., 0.)["failures"]


@pytest.mark.parametrize("key", ["frames_sha256", "catalog", "instrument_sha256",
                                 "deadline_seconds", "seed"])
def test_benchmark_rejects_unpaired_runs(key):
    with pytest.raises(ValueError, match=key):
        benchmark["compare"](sample(), dict(sample(), **{key: "changed"}), 0.25, 0.1)


def test_benchmark_projects_residuals_onto_the_trail():
    report = {"detection": {"trail": {"angle_deg": 90.}}, "search": [], "solved": True,
              "identity": {"catalog": {"name": "stars", "reference_epoch": "J2016.0"}},
              "retried_with_trail_prior": {"solved": True},
              "pairs": [{"residual_px": [0.1, -1.]}, {"residual_px": [0.2, 3.]}]}
    result = benchmark["frame_result"](report, None, 0.1)
    assert result["along_px"] == pytest.approx(2.)
    assert result["random_solved"] is None
    assert result["retries"] == ["retried_with_trail_prior"]
    assert result["catalog"]["reference_epoch"] == "J2016.0"


def test_benchmark_pairs_motion_with_each_frame(tmp_path):
    path = tmp_path / "motion.txt"
    path.write_text("# pixels degrees\n42 -75.5\n\n-\n")
    assert benchmark["read_trails"](path, 2) == [
        {"trail_length": 42., "trail_angle": -75.5}, {},
    ]
    with pytest.raises(ValueError, match="expected 3 trail entries"):
        benchmark["read_trails"](path, 3)
    for bad in ["0 90", "40 nan", "inf 0", "30", "1 2 3"]:
        path.write_text(bad)
        with pytest.raises(ValueError, match="positive length"):
            benchmark["read_trails"](path, 1)


@pytest.mark.parametrize("key,value", [
    ("motion", {"trail_length": 42., "trail_angle": 30.}),
    ("catalog", {"fingerprint": "other"}),
    ("random_solved", False),
])
def test_benchmark_checks_each_frame_even_when_the_last_matches(key, value):
    old, new = sample(), sample()
    new["results"][0][key] = value
    with pytest.raises(ValueError, match="frame 1"):
        benchmark["compare"](old, new, 0.25, 0.1)


def test_benchmark_accepts_older_single_catalog_results():
    old, new = sample(), sample()
    for row in new["results"]:
        row["catalog"] = dict(old["catalog"], reference_epoch="J2000.0")
    assert not benchmark["compare"](old, new, 0., 0.)["failures"]
    new["results"][1]["catalog"]["fingerprint"] = "different"
    with pytest.raises(ValueError, match="frame 2"):
        benchmark["compare"](old, new, 0., 0.)
