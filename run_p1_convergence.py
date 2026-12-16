"""Reproduce the p=1 tidal benchmark and vary its outer matching endpoint."""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal, InvalidOperation, localcontext
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import subprocess
import sys
import tempfile

from numerics import (
    BACKGROUND_HORIZON_ORDER,
    BACKGROUND_TAYLOR_ORDER,
    FINAL_BACKGROUND_RESIDUAL_LIMIT,
    MATCHING_RESIDUAL_LIMIT,
    ROOT,
    SHOOTING_RESIDUAL_TOLERANCE,
    atomic_json,
)

DEFAULT_RADII = ("28", "36", "40", "44", "48")
BASELINE_REQUEST = ROOT / "validation/baseline/request.json"
BASELINE_RESULT = ROOT / "validation/baseline/result.json"
REFERENCES = ROOT / "reference/love_number_results.json"


def write_convergence_table(output, radii):
    reference = json.loads(REFERENCES.read_text())
    archived = {Decimal(row["R"]): row["k2_horizon"] for row in reference["cutoff_table"]}
    rows = []
    previous = None
    with localcontext() as context:
        context.prec = 90
        for index, radius in enumerate(radii, start=1):
            checkpoint = output / f"cutoff_{index}.json"
            if not checkpoint.exists():
                break
            point = json.loads(checkpoint.read_text())
            k2 = Decimal(point["k2"])
            archived_k2 = archived.get(radius)
            rows.append({
                "outer_radius_over_rh": str(radius),
                "k2_horizon": point["k2"],
                "lambda_E_over_rh5": point["lambda_over_rh5"],
                "b_over_a_rh5": point["response_b_over_a_rh5"],
                "abs_change_k2_from_previous_radius": str(abs(k2 - previous)) if previous is not None else "",
                "archived_k2_horizon": archived_k2 or "",
                "abs_difference_from_archived_k2": str(abs(k2 - Decimal(archived_k2))) if archived_k2 else "",
                "matching_residual": point["matching_residual"],
                "sigma_min_column_normalized": point["sigma_min_column_normalized"],
                "sigma_max_column_normalized": point["sigma_max_column_normalized"],
                "sigma_min_over_sigma_max": point["sigma_min_over_sigma_max"],
            })
            previous = k2

    if rows:
        with (output / "convergence.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--radii", nargs="+", default=DEFAULT_RADII,
        help="Increasing tidal outer radii in units of r_h (default: 28 36 40 44 48).",
    )
    parser.add_argument(
        "--output", type=Path,
        help="Path to a new output directory (default: a fresh p1_* folder under benchmark_runs).",
    )
    args = parser.parse_args()
    try:
        radii = [Decimal(value) for value in args.radii]
    except InvalidOperation:
        parser.error("--radii must contain valid decimal numbers.")
    if (len(radii) < 2 or not all(radius.is_finite() for radius in radii)
            or not all(left < right for left, right in zip([Decimal(6), *radii], radii))):
        parser.error("--radii requires at least two strictly increasing radii above 6.")

    baseline = json.loads(BASELINE_REQUEST.read_text())["numerics"]
    background_outer = max(Decimal(baseline["outer"]), radii[-1])
    precision_limit = (Decimal(baseline["digits"]) - 40) * Decimal(10).ln() / 2
    if background_outer > precision_limit:
        parser.error("Outer radius exceeds the working-precision guard for the archived settings.")
    numerics = {**baseline, "outer": str(background_outer)}
    saved_background = json.loads(BASELINE_RESULT.read_text())["background"]
    background_seed = {"radius": saved_background["outer_radius"], "delta": saved_background["delta"]}
    if args.output:
        output = args.output.resolve()
        try:
            output.mkdir(parents=True, exist_ok=False)
        except FileExistsError:
            parser.error(f"--output already exists: {output}")
    else:
        parent = ROOT / "benchmark_runs"
        parent.mkdir(exist_ok=True)
        output = Path(tempfile.mkdtemp(prefix="p1_", dir=parent))

    request = {"p": "1", "alpha": "0.5", "numerics": numerics, "background_seed": background_seed,
               "tidal_outer_radii": [str(radius) for radius in radii]}
    config_bytes = json.dumps(request, sort_keys=True).encode("utf-8")
    request.update(workdir=str(output), configuration_hash=hashlib.sha256(config_bytes).hexdigest())
    settings = {
        "p": "1", "alpha_over_rh2": "0.5", "internal_m2": 1,
        "archived_settings": baseline, "numerics": numerics,
        "shared_background_outer_radius_over_rh": str(background_outer),
        "tidal_outer_radii_over_rh": request["tidal_outer_radii"],
        "matching_radius_over_rh": "6", "shifted_matching_radius_over_rh": "8",
        "background": {
            "initial_shot_from_archived_baseline": background_seed,
            "horizon_order": BACKGROUND_HORIZON_ORDER,
            "taylor_order": BACKGROUND_TAYLOR_ORDER,
            "decimal_precision": numerics["digits"] + 10,
            "step_fraction": "0.07", "max_step": "0.35",
            "shooting_boundary_residual_tolerance": SHOOTING_RESIDUAL_TOLERANCE,
            "shooting_delta_tolerance": None,
            "final_boundary_residual_limit": FINAL_BACKGROUND_RESIDUAL_LIMIT,
        },
        "tidal": {
            "max_step": "0.2", "matching_residual_limit": MATCHING_RESIDUAL_LIMIT,
            "matching_residual": "max_abs(H*c - O*coeff) / (1 + max_abs(H*c))",
            "singular_values": (
                "SVD of [H, -response, -decaying_massive_1, -decaying_massive_2] "
                "at the matching radius, after dividing each column by its Euclidean norm "
                "in the solver's KI coordinates. The unit-tide column is excluded."
            ),
            "interpretation": (
                "The singular values diagnose the static homogeneous matching problem at this "
                "branch point in these coordinates. Successive cutoff differences are empirical."
            ),
        },
        "runtime": {
            "python": platform.python_version(),
            **{package: importlib.metadata.version(package) for package in ("mpmath", "sympy")},
        },
    }
    atomic_json(output / "baseline_settings.json", settings)
    atomic_json(output / "request.json", request)
    print(f"p=1, alpha/r_h^2=0.5; output: {output}", flush=True)
    try:
        subprocess.run(
            [sys.executable, str(ROOT / "numerics.py"), "--request", str(output / "request.json")],
            cwd=ROOT, check=True,
        )
    finally:
        rows = write_convergence_table(output, radii)
        if rows:
            print(f"Convergence table ({len(rows)}/{len(radii)} rows): {output / 'convergence.csv'}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
