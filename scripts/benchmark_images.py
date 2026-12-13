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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("frames", type=Path, help="Text file with one FITS path per line")
    parser.add_argument("--catalog", required=True)
    parser.add_argument("--instrument")
    parser.add_argument("--deadline", type=float, default=3.0)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    if not math.isfinite(args.deadline) or args.deadline <= 0:
        parser.error("--deadline must be a positive, finite number of seconds")
    paths = [args.frames.parent / s.strip() for s in args.frames.read_text().splitlines()
             if s.strip() and not s.lstrip().startswith("#")]
    if not paths:
        parser.error("the frame list is empty")
    digest = hashlib.sha256()
    for path in paths:
        with path.open("rb") as file:
            frame_hash = hashlib.sha256()
            for chunk in iter(lambda: file.read(1 << 20), b""):
                frame_hash.update(chunk)
            digest.update(frame_hash.digest())

    solver = fayde.Solver(args.catalog, indexes=[])
    rng = random.Random(args.seed)
    seconds, residuals = [], []
    image_timeouts = controls = false_positives = control_timeouts = 0
    for path in paths:
        start = time.perf_counter()
        report = solver.solve_image(path, instrument=args.instrument, no_header_wcs=True,
                                    deadline=args.deadline)
        seconds.append(time.perf_counter() - start)
        image_timeouts += int(timed_out(report))
        if report["solved"]:
            residuals.append(report["rms_px"])
        control = random_control(solver, report, rng, args.deadline)
        if control is not None:
            controls += 1
            false_positives += int(control["solved"])
            control_timeouts += int(timed_out(control))
    seconds.sort()
    print(json.dumps({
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
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
