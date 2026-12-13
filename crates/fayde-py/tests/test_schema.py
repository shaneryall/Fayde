"""Exercise all three solve outcomes with the same small synthetic field."""

import json
import math
from pathlib import Path

import jsonschema
import pytest

import fayde


def test_solve_report_schema(tmp_path):
    root = Path(__file__).resolve().parents[3]
    schema = json.loads((root / "docs/reference/solve-v1.schema.json").read_text(encoding="utf-8"))
    jsonschema.Draft202012Validator.check_schema(schema)
    validator = jsonschema.Draft202012Validator(schema)
    # Inverse tangent plane at (150°, 0°), 2 arcseconds per pixel, east to the left.
    x = [20, 89, 140, 55, 86, 62, 159, 48, 125, 180, 143, 13]
    y = [32, 65, 86, 170, 112, 91, 144, 98, 174, 43, 12, 130]
    table = tmp_path / "stars.csv"
    rows = ["ra,dec,mag"]
    for i, (px, py) in enumerate(zip(x, y)):
        u = math.radians((99.5 - px) / 1800)
        v = math.radians((py - 99.5) / 1800)
        ra = 150 + math.degrees(math.atan(u))
        dec = math.degrees(math.atan2(v, math.hypot(1, u)))
        rows.append(f"{ra},{dec},{8 + i / 4}")
    table.write_text("\n".join(rows) + "\n", encoding="ascii")
    solver = fayde.Solver(table, indexes=[])
    args = dict(width=200, height=200, ra=150, dec=0, scale=2, radius=0.1)
    report = solver.solve(x, y, **args)
    assert report["solved"] and report["matches"] == len(x)
    validator.validate(report)
    assert not validator.is_valid(dict(report, crval_deg=[150.0]))
    assert not validator.is_valid(dict(report, matches=-1))
    without_error_estimate = report.copy()
    del without_error_estimate["worst_sigma_arcsec"]
    assert not validator.is_valid(without_error_estimate)
    miss = solver.solve(x, y, max_hypotheses=0, **args)
    assert not miss["solved"] and not miss.get("error")
    validator.validate(miss)
    with pytest.raises(fayde.FaydeError) as exc:
        solver.solve(x, y, pixel_error=-1, **args)
    validator.validate(exc.value.report)
    assert not validator.is_valid(dict(exc.value.report, solved=True))
