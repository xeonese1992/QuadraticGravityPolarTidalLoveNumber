"""Repeat p=1 tidal matching at 40, 44 and 48 r_h on a 56 r_h background."""
from __future__ import annotations

import csv
from decimal import Decimal, localcontext
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import platform
import subprocess
import sys
import tempfile

from numerics import ROOT, atomic_json
from run_p1_convergence import write_convergence_table


BACKGROUND_RADIUS = Decimal("56")
TIDAL_RADII = tuple(map(Decimal, ("40", "44", "48")))
COMPARISON = ROOT / "validation" / "p1_convergence"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def main():
    settings = read_json(COMPARISON / "baseline_settings.json")
    with (COMPARISON / "convergence.csv").open(encoding="utf-8", newline="") as handle:
        previous = {
            Decimal(row["outer_radius_over_rh"]): row["k2_horizon"]
            for row in csv.DictReader(handle)
        }
    if (
        Decimal(settings["shared_background_outer_radius_over_rh"]) != 48
        or Decimal(settings["p"]) != 1
        or Decimal(settings["alpha_over_rh2"]) != Decimal("0.5")
        or any(radius not in previous for radius in TIDAL_RADII)
    ):
        raise ValueError("The packaged 48 r_h comparison must contain the three p=1 tidal radii.")

    numerics = {**settings["numerics"], "outer": str(BACKGROUND_RADIUS)}
    radii = [str(radius) for radius in TIDAL_RADII]
    request = {
        "p": settings["p"],
        "alpha": settings["alpha_over_rh2"],
        "numerics": numerics,
        "background_seed": settings["background"]["initial_shot_from_archived_baseline"],
        "tidal_outer_radii": radii,
    }
    config_bytes = json.dumps(request, sort_keys=True).encode("utf-8")
    parent = ROOT / "benchmark_runs"
    parent.mkdir(exist_ok=True)
    output = Path(tempfile.mkdtemp(prefix="p1_background56_", dir=parent))
    request.update(workdir=str(output), configuration_hash=hashlib.sha256(config_bytes).hexdigest())
    settings.update(
        numerics=numerics,
        shared_background_outer_radius_over_rh=str(BACKGROUND_RADIUS),
        tidal_outer_radii_over_rh=radii,
        comparison_background_outer_radius_over_rh="48",
        runtime={"python": platform.python_version(), **{name: version(name) for name in ("mpmath", "sympy")}},
    )
    atomic_json(output / "baseline_settings.json", settings)
    atomic_json(output / "request.json", request)
    print(f"p=1, background=56 r_h, tidal endpoints=40, 44, 48 r_h\nRun directory: {output}", flush=True)
    subprocess.run(
        [sys.executable, str(ROOT / "numerics.py"), "--request", str(output / "request.json")],
        cwd=ROOT,
        check=True,
    )

    result = read_json(output / "result.json")
    background = result["background"]
    if (
        Decimal(result["p"]) != 1
        or Decimal(background["outer_radius"]) != BACKGROUND_RADIUS
        or tuple(map(Decimal, result["cutoff_radii_internal"])) != TIDAL_RADII
        or result["configuration_hash"] != request["configuration_hash"]
    ):
        raise RuntimeError("The completed solver output does not match the requested benchmark.")
    rows = write_convergence_table(output, TIDAL_RADII)
    if len(rows) != len(TIDAL_RADII):
        raise RuntimeError("The solver did not produce all three cutoff rows.")

    comparison_rows = []
    with localcontext() as context:
        context.prec = numerics["digits"]
        for row, radius in zip(rows, TIDAL_RADII):
            old_k2 = previous[radius]
            shift = Decimal(row["k2_horizon"]) - Decimal(old_k2)
            comparison_rows.append({
                "p": result["p"],
                "alpha_over_rh2": result["alpha_over_rh2"],
                "background_outer_radius_over_rh": str(BACKGROUND_RADIUS),
                **row,
                "k2_horizon_background48": old_k2,
                "delta_k2_background56_minus_background48": str(shift),
                "mass_over_rh": result["mass_over_rh"],
                "A_infinity_estimate": background["A_infinity_estimate"],
                "background_boundary_residual": background["boundary_residual"],
                "solver_status": result["status"],
            })

    csv_path = parent / f"{output.name}_convergence.csv"
    temporary = csv_path.with_suffix(".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(comparison_rows[0]))
        writer.writeheader()
        writer.writerows(comparison_rows)
    temporary.replace(csv_path)
    print(f"Solver status: {result['status']}\nCSV to upload: {csv_path}", flush=True)


if __name__ == "__main__":
    main()
