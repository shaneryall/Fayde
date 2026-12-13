"""Measure image solves and random source lists against the installed Fayde wheel."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import random
import statistics
import sys
import time

import fayde


def peak_rss_bytes():
    if sys.platform not in ("linux", "darwin"):
        return None
    import resource

    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss if sys.platform == "darwin" else rss * 1024


def random_control(solver, report, rng, deadline):
    """Use the image size, pointing, scale and epoch with 40 uniform random positions."""
    priors = report["priors"]
    pointing, scale = priors["pointing"], priors["scale"]
    if not pointing or not scale:
        return None
    image = report["detection"]["image"]
    w, h = image["width"], image["height"]
    return solver.solve(
        [rng.random() * w for _ in range(40)],
        [rng.random() * h for _ in range(40)],
        width=w, height=h, ra=pointing["ra_deg"], dec=pointing["dec_deg"],
        radius=pointing["radius_deg"], pointing_sigma=pointing["sigma_deg"],
        scale=scale["arcsec_per_px"],
        scale_sigma=scale["sigma_arcsec_per_px"] / scale["arcsec_per_px"],
        epoch=(priors.get("epoch") or {}).get("julian_year"), deadline=deadline,
    )


def timed_out(report):
    return any(stage["outcome"] == "deadline" for stage in report["search"])


def read_trails(path, count):
    if path is None:
        return [{} for _ in range(count)]
    rows = []
    for line_number, line in enumerate(path.read_text().splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if line == "-":
            rows.append({})
            continue
        try:
            length, angle = map(float, line.split())
            if not (length > 0 and math.isfinite(length) and math.isfinite(angle)):
                raise ValueError
        except ValueError as exc:
            raise ValueError(f"{path}:{line_number}: expected positive length and finite angle") from exc
        rows.append({"trail_length": length, "trail_angle": angle})
    if len(rows) != count:
        raise ValueError(f"{path}: expected {count} trail entries, found {len(rows)}")
    return rows


def frame_result(report, control, elapsed):
    trail = report["detection"].get("trail")
    along = None
    if report["solved"] and trail and report["pairs"]:
        theta = math.radians(trail["angle_deg"])
        c, s = math.cos(theta), math.sin(theta)
        along = statistics.median(
            abs(c * dx + s * dy) for dx, dy in (p["residual_px"] for p in report["pairs"])
        )
    return {
        "solved": report["solved"], "timeout": timed_out(report), "seconds": elapsed,
        "catalog": {key: report["identity"]["catalog"].get(key)
                    for key in ("name", "release", "fingerprint", "reference_epoch")},
        "retries": [k for k in report if k.startswith("retried_")],
        "fit_source_limit": report["detection"].get("fit_source_limit"),
        "rms_px": report.get("rms_px"), "along_px": along, "matches": report.get("matches"),
        "random_solved": control["solved"] if control is not None else None,
        "random_timeout": timed_out(control) if control is not None else None,
    }


def compare(before, after, max_slowdown, max_error_increase):
    for key in ("frames_sha256", "frames", "catalog", "instrument_sha256", "seed",
                "deadline_seconds"):
        if before[key] != after[key]:
            raise ValueError(f"baseline differs in {key}")
    if len(before["results"]) != after["frames"]:
        raise ValueError("baseline has the wrong number of results")
    pairs = list(zip(before["results"], after["results"], strict=True))
    for i, (a, b) in enumerate(pairs, 1):
        if a.get("motion") != b.get("motion"):
            raise ValueError(f"frame {i} has different trail inputs")
        # Older runs recorded only the final catalog, without its reference epoch.
        if "catalog" not in a and "catalog" in b:
            current = {key: b["catalog"].get(key) for key in before["catalog"]}
            if before["catalog"] != current:
                raise ValueError(f"frame {i} has different catalog metadata")
        elif a.get("catalog") != b.get("catalog"):
            raise ValueError(f"frame {i} has different catalog metadata")
        if (before["random_controls"] == after["random_controls"]
                and (a.get("random_solved") is None) != (b.get("random_solved") is None)):
            raise ValueError(f"frame {i} has different random control coverage")
    # Report one-based frame numbers in input order, excluding blank lines and comments.
    lost = [i for i, (a, b) in enumerate(pairs, 1) if a["solved"] and not b["solved"]]
    gained = [i for i, (a, b) in enumerate(pairs, 1) if b["solved"] and not a["solved"]]
    failures = []
    if lost:
        failures.append("lost solutions")
    if after["random_solved"]:
        failures.append("random control solved")
    if after["random_controls"] < before["random_controls"]:
        failures.append("fewer random controls")
    for key in ("image_timeouts", "random_timeouts"):
        if after[key] > before[key]:
            failures.append(key)
    if after["seconds_p95"] > before["seconds_p95"] * (1 + max_slowdown):
        failures.append("seconds_p95")
    metrics = {}
    for key in ("rms_px", "along_px"):
        common = [(a[key], b[key]) for a, b in pairs
                  if a[key] is not None and b[key] is not None]
        if not common:
            continue
        old, new = (statistics.median(v) for v in zip(*common))
        metrics[key] = {"frames": len(common), "before": old, "after": new}
        if new > old + max_error_increase:
            failures.append(key)
    return {"baseline_commit": before["commit"], "lost": lost, "gained": gained,
            "paired_medians": metrics, "failures": failures}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("frames", type=Path, help="Text file with one FITS path per line")
    parser.add_argument("--catalog", required=True)
    parser.add_argument("--instrument")
    parser.add_argument("--trails", type=Path,
                        help="One trail length in pixels and angle in degrees per frame, or - to omit")
    parser.add_argument("--deadline", type=float, default=3.0)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--baseline", type=Path, help="Compare with a previous JSON report")
    parser.add_argument("--max-slowdown", type=float, default=0.25,
                        help="Allowed fractional increase in 95th percentile time (default 0.25)")
    parser.add_argument("--max-error-increase", type=float, default=0.1,
                        help="Allowed increase in each paired median residual in pixels (default 0.1)")
    args = parser.parse_args()
    if not math.isfinite(args.deadline) or args.deadline <= 0:
        parser.error("--deadline must be a positive, finite number of seconds")
    if any(not math.isfinite(x) or x < 0 for x in (args.max_slowdown, args.max_error_increase)):
        parser.error("comparison limits must be finite and nonnegative")
    baseline = None
    if args.baseline:
        try:
            baseline = json.loads(args.baseline.read_text())
        except (OSError, ValueError) as exc:
            parser.error(f"cannot read baseline ({exc})")
        if not isinstance(baseline, dict) or not isinstance(baseline.get("results"), list):
            parser.error("baseline needs per-frame results from benchmark_images.py")
    paths = [args.frames.parent / s.strip() for s in args.frames.read_text().splitlines()
             if s.strip() and not s.lstrip().startswith("#")]
    if not paths:
        parser.error("the frame list is empty")
    try:
        trails = read_trails(args.trails, len(paths))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    digest = hashlib.sha256()
    for path in paths:
        with path.open("rb") as file:
            frame_hash = hashlib.sha256()
            for chunk in iter(lambda: file.read(1 << 20), b""):
                frame_hash.update(chunk)
            digest.update(frame_hash.digest())

    solver = fayde.Solver(args.catalog, indexes=[])
    rng = random.Random(args.seed)
    seconds, residuals, results = [], [], []
    image_timeouts = controls = false_positives = control_timeouts = 0
    for path, motion in zip(paths, trails, strict=True):
        start = time.perf_counter()
        report = solver.solve_image(path, instrument=args.instrument, no_header_wcs=True,
                                    deadline=args.deadline, **motion)
        seconds.append(time.perf_counter() - start)
        image_timeouts += int(timed_out(report))
        if report["solved"]:
            residuals.append(report["rms_px"])
        control = random_control(solver, report, rng, args.deadline)
        results.append(dict(frame_result(report, control, seconds[-1]), motion=motion or None))
        if control is not None:
            controls += 1
            false_positives += int(control["solved"])
            control_timeouts += int(timed_out(control))
    seconds.sort()
    summary = {
        "version": fayde.__version__, "commit": fayde.commit,
        "catalog": {k: v for k, v in report["identity"]["catalog"].items()
                    if k in ("name", "release", "fingerprint")},
        "instrument_sha256": (hashlib.sha256(Path(args.instrument).read_bytes()).hexdigest()
                              if args.instrument else None),
        "frames_sha256": digest.hexdigest(), "frames": len(paths),
        "deadline_seconds": args.deadline, "seed": args.seed,
        "solved": len(residuals), "solve_rate": len(residuals) / len(paths),
        "image_timeouts": image_timeouts,
        "random_controls": controls, "random_solved": false_positives,
        "random_timeouts": control_timeouts,
        "seconds_median": statistics.median(seconds),
        "seconds_p95": seconds[math.ceil(0.95 * len(seconds)) - 1],
        "rms_px_median": statistics.median(residuals) if residuals else None,
        "process_peak_rss_bytes": peak_rss_bytes(),
        "results": results,
    }
    if baseline is not None:
        try:
            summary["comparison"] = compare(baseline, summary, args.max_slowdown,
                                            args.max_error_increase)
        except (ValueError, KeyError, TypeError) as exc:
            parser.error(f"incompatible baseline ({exc})")
    print(json.dumps(summary, indent=2, allow_nan=False))
    if baseline is not None and summary["comparison"]["failures"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
