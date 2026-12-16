"""Run the p=1 numerical sensitivity budget beside numerics.py.

Run: python run_p1_uncertainty.py --workers 4
Use --plan to see all runs without solving. The existing solver dependencies suffice.
"""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal as D, getcontext, localcontext
from functools import partial
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numerics

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "validation" / "p1_convergence"
BACKGROUND_KEYS = (
    "digits", "outer", "epsilon_background", "background_horizon_order",
    "background_taylor_order", "shooting_residual_tolerance",
)
VARIATIONS = {
    "matching_radius": ("5.5", "8"),
    "epsilon_tide": ("0.0002", "0.0008"),
    "horizon_order": (14, 20),
    "asymptotic_order": (24, 32),
    "integration_order": (20, 26),
    "digits": (95, 100),
    "fraction": ("0.03", "0.02"),
    "tidal_max_step": ("0.15", "0.10"),
    "shooting_residual_tolerance": ("1e-45", "1e-60"),
    "epsilon_background": ("0.00075", "0.0005"),
    "background_horizon_order": (24, 26),
    "background_taylor_order": (34, 38),
}
RADII = ("40", "44", "48")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def make_plan(reference):
    settings = {
        **reference["numerics"],
        "outer": "56",
        "matching_radius": reference["matching_radius_over_rh"],
        "tidal_max_step": reference["tidal"]["max_step"],
        "background_horizon_order": reference["background"]["horizon_order"],
        "background_taylor_order": reference["background"]["taylor_order"],
        "shooting_residual_tolerance": reference["background"]["shooting_boundary_residual_tolerance"],
    }
    plan = [{"id": "baseline", "factor": "baseline", "settings": settings, "radii": RADII}]
    for factor, values in VARIATIONS.items():
        for i, value in enumerate(values, 1):
            plan.append({
                "id": f"{factor}_{i}", "factor": factor,
                "settings": {**settings, factor: value}, "radii": RADII[-1:],
            })
    combined = {key: values[-1] for key, values in VARIATIONS.items()}
    combined["epsilon_tide"] = "0.0002"
    plan.append({
        "id": "joint_refinement", "factor": "joint_refinement",
        "settings": {**settings, **combined}, "radii": RADII[-1:],
    })
    return plan


def solve_case(path):
    case = read_json(path)
    work = path.parent
    settings = case["settings"]
    progress = numerics.Progress(work / "progress.json")
    progress.set("loading solver", .01)
    op = numerics.import_operators(work)
    q, mp = op.q, op.mp
    mp.mp.dps = settings["digits"]

    progress.set("background shooting", .04)
    if case["shared_background"]:
        background = Path(case["shared_background"])
        metadata = read_json(background / "background_metadata.json")
        with (background / "background.csv").open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        q.bg.RH = D(1)
    else:
        # The hooks apply only within this one worker process.
        numerics.BACKGROUND_HORIZON_ORDER = settings["background_horizon_order"]
        numerics.BACKGROUND_TAYLOR_ORDER = settings["background_taylor_order"]
        numerics.root_near = partial(numerics.root_near, tol=settings["shooting_residual_tolerance"])
        rows, metadata = numerics.solve_background(
            op, mp.mpf(1), mp.mpf(settings["outer"]), settings, work, progress,
            seed=case["background_seed"],
        )
    if (D(metadata["outer_radius"]) != D(settings["outer"])
            or metadata["working_digits"] != settings["digits"]
            or abs(D(metadata["boundary_residual"])) >= D(settings["shooting_residual_tolerance"])):
        raise RuntimeError("Background metadata or achieved shooting residual fails this case's settings.")
    q.metadata, q.records = metadata, rows
    mp.mp.dps = settings["digits"]
    getcontext().prec = settings["digits"] + 10

    import endpoints
    progress.set("horizon and outer series", .28)
    horizon = endpoints.build_horizon(order=settings["horizon_order"])
    asymptotic = endpoints.build_asym(
        order=settings["asymptotic_order"] + 4, mass=metadata["finite_radius_mass"],
    )

    import solve_matching as solver
    import verify_and_reconstruct as verify
    solver.HORIZON, solver.ASY = horizon, asymptotic
    solver.ANORM = mp.mpf(metadata["A_infinity_estimate"])
    solver.lc.RADII = [mp.mpf(row["r"]) for row in rows]
    solver.lc.series.cache_clear()
    solver.integrate = partial(solver.integrate, maxstep=settings["tidal_max_step"])
    solver.PROGRESS_HOOK = progress.integration
    match = settings["matching_radius"]
    tide_controls = dict(
        match=match, eps=settings["epsilon_tide"],
        order=settings["integration_order"], fraction=settings["fraction"],
    )
    progress.base, progress.width = .36, .18
    progress.set("horizon basis integration", progress.base)
    solver.get_horizon(**tide_controls)

    points = []
    for index, radius in enumerate(case["radii"]):
        progress.width = .36 / len(case["radii"])
        progress.base = .55 + index * progress.width
        progress.set(f"tidal matching at {radius} r_h", progress.base)
        solution = solver.match_problem(
            outer=radius, match=match, eps=settings["epsilon_tide"],
            integration_order=settings["integration_order"],
            asym_order=settings["asymptotic_order"], fraction=settings["fraction"],
        )
        if mp.mpf(solution["matching_residual"]) > mp.mpf(numerics.MATCHING_RESIDUAL_LIMIT):
            raise RuntimeError(f"Matching residual too large at R_o={radius} r_h.")
        records = solution["physical_records"]
        residuals = []
        for location in (mp.mpf("1.1"), mp.mpf(3), mp.mpf(match)):
            rec = min(records, key=lambda row: abs(mp.mpf(row["r"]) - location))
            result = verify.reconstruct_at(mp.mpf(rec["r"]), mp.matrix(rec["state"]))
            residuals.append(mp.mpf(result["original_equation_checks"]["maximum_normalized"]))
        equation_residual = max(residuals)
        if equation_residual > mp.mpf("1e-24"):
            raise RuntimeError(f"Original-equation residual too large at R_o={radius} r_h.")
        points.append({
            "tidal_radius_over_rh": radius,
            "k2_horizon": str(mp.mpf(solution["outer_coefficients"][1][0]) / 2),
            "mass_over_rh": metadata["finite_radius_mass"],
            "A_infinity_estimate": metadata["A_infinity_estimate"],
            "delta": metadata["delta"],
            "background_boundary_residual": metadata["boundary_residual"],
            "maximum_background_residual": metadata["maximum_background_residual"],
            "matching_residual": solution["matching_residual"],
            "maximum_original_equation_residual": str(equation_residual),
            "sigma_min_over_sigma_max": solution["homogeneous_matching_svd"]["sigma_min_over_sigma_max"],
        })
        numerics.atomic_json(work / "points.json", points)
    progress.set("complete", 1)


def run_batch(jobs, workers, outcomes, total):
    pending, active = list(jobs), {}
    try:
        while pending or active:
            while pending and len(active) < workers:
                case, path = pending.pop(0)
                log = (path.parent / "worker.log").open("w", encoding="utf-8")
                try:
                    proc = subprocess.Popen(
                        [sys.executable, "-u", str(Path(__file__).resolve()), "--worker", str(path)],
                        cwd=ROOT, stdout=log, stderr=subprocess.STDOUT,
                    )
                except BaseException:
                    log.close()
                    raise
                active[case["id"]] = (proc, log, path)
            for name, (proc, log, path) in list(active.items()):
                code = proc.poll()
                if code is not None:
                    log.close()
                    outcomes[name] = code
                    del active[name]
                    print(f"[{len(outcomes)}/{total}] {name}: "
                          f"{'done' if code == 0 else 'failed; see ' + str(path.parent / 'worker.log')}", flush=True)
            if active:
                labels = []
                for name, (_, _, path) in active.items():
                    progress_path = path.parent / "progress.json"
                    state = read_json(progress_path) if progress_path.exists() else {}
                    labels.append(f"{name} {100 * state.get('fraction', 0):.0f}% {state.get('phase', 'starting')}")
                print(f"[{len(outcomes)}/{total}] " + " | ".join(labels), flush=True)
                time.sleep(15)
    finally:
        for proc, log, _ in active.values():
            if proc.poll() is None:
                proc.terminate()
            log.close()
        for proc, _, _ in active.values():
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait()
def cutoff_terms(points, archived):
    k = [D(point["k2_horizon"]) for point in points]
    x = [D(point["tidal_radius_over_rh"]) for point in points]
    n = 6 - D(points[-1]["mass_over_rh"])
    f = [(n * radius.ln() - radius).exp() for radius in x]
    intercepts = [k[i+1] + (k[i+1] - k[i]) * f[i+1] / (f[i] - f[i+1]) for i in range(2)]
    tidal = max(abs(value - k[-1]) for value in intercepts)
    background = max(abs(value - archived[radius]) for radius, value in zip(x, k))
    return tidal, background


def justified_rounding(value, uncertainty):
    # Require both ends of the empirical interval to round to the same value.
    if value == 0 or uncertainty <= 0:
        return 0, ""
    for digits in range(48, 0, -1):
        quantum = D(1).scaleb(value.adjusted() - digits + 1)
        lower = (value - uncertainty).quantize(quantum)
        upper = (value + uncertainty).quantize(quantum)
        if lower == upper:
            return digits, str(lower)
    return 0, ""


def write_csv(run, plan, outcomes, archived):
    rows = []
    maxima = {}
    with localcontext() as context:
        context.prec = 90
        baseline_path = run / "baseline" / "points.json"
        baseline = read_json(baseline_path) if baseline_path.exists() else []
        central = D(baseline[-1]["k2_horizon"]) if outcomes.get("baseline") == 0 and len(baseline) == 3 else None
        for case in plan:
            name, factor = case["id"], case["factor"]
            path = run / name / "points.json"
            points = read_json(path) if path.exists() else []
            ok = outcomes.get(name) == 0 and len(points) == len(case["radii"])
            settings = {
                f"setting_{key}": value for key, value in case["settings"].items()
                if key not in ("cutoff", "absolute_tolerance", "relative_tolerance")
            }
            for point in points or [{}]:
                row = {"row_type": "run", "case": name, "factor": factor, "p": "1",
                       "alpha_over_rh2": "0.5",
                       "status": "ok" if ok else "failed" if name in outcomes else "not_run",
                       **settings, **point}
                if ok and central is not None and point["tidal_radius_over_rh"] == RADII[-1]:
                    shift = D(point["k2_horizon"]) - central
                    row.update(delta_k2=str(shift), abs_delta_k2=str(abs(shift)))
                    if factor != "baseline":
                        maxima[factor] = max(maxima.get(factor, D(0)), abs(shift))
                if not ok and name in outcomes:
                    row["note"] = f"See {name}/worker.log"
                rows.append(row)
        for factor in VARIATIONS:
            valid = sum(row["factor"] == factor and row["status"] == "ok" for row in rows)
            rows.append({"row_type": "sensitivity", "factor": factor,
                         "status": "ok" if valid == 2 else "incomplete",
                         "abs_delta_k2": str(maxima[factor]) if factor in maxima else "",
                         "note": "Maximum absolute change from the baseline at the same tidal radius"})
        if central is not None:
            tidal, bg = cutoff_terms(baseline, archived)
            rows.extend([
                {"row_type": "sensitivity", "factor": "tidal_outer_radius", "status": "estimated",
                 "abs_delta_k2": str(tidal), "note": "Envelope of fixed-power fits to 40/44 and 44/48 on the new background"},
                {"row_type": "sensitivity", "factor": "background_outer_radius", "status": "measured",
                 "abs_delta_k2": str(bg), "note": "Largest change from the packaged 48 r_h background at fixed tidal radius"},
            ])
        complete = central is not None and all(
            row["status"] == "ok" for row in rows
            if row["factor"] not in ("tidal_outer_radius", "background_outer_radius")
        )
        if complete:
            one_at_a_time = sum(maxima[factor] for factor in VARIATIONS)
            joint = maxima["joint_refinement"]
            combined = max(one_at_a_time, joint) + tidal + bg
            digits, rounded = justified_rounding(central, combined)
            rows.append({
                "row_type": "combined", "status": "empirical", "k2_horizon": str(central),
                "one_at_a_time_sum": str(one_at_a_time), "joint_refinement_shift": str(joint),
                "tidal_cutoff_estimate": str(tidal), "background_cutoff_sensitivity": str(bg),
                "combined_abs_uncertainty": str(combined), "justified_significant_digits": digits,
                "rounded_k2": rounded,
                "note": "max(sum of individual maxima, joint shift) + tidal estimate + background shift. "
                        "Digits use identical rounding at both ends of the resulting interval. Not a rigorous bound.",
            })
        else:
            rows.append({"row_type": "combined", "status": "incomplete",
                         "note": "Combined uncertainty and justified digits require all planned cases to pass."})
    columns = list(dict.fromkeys(key for row in rows for key in row))
    target = run.parent / f"{run.name}.csv"
    temporary = target.with_suffix(".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(target)
    return target


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4, help="Concurrent variation jobs (default: 4).")
    parser.add_argument("--plan", action="store_true", help="Print the run settings and exit.")
    parser.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        solve_case(args.worker)
        return 0
    if args.workers < 1:
        parser.error("--workers must be positive.")

    reference = read_json(REFERENCE / "baseline_settings.json")
    if D(reference["p"]) != 1 or D(reference["alpha_over_rh2"]) != D("0.5"):
        raise ValueError("The packaged comparison must be for p=1 and alpha/r_h^2=0.5.")
    plan = make_plan(reference)
    if args.plan:
        print(json.dumps(plan, indent=2))
        return 0
    with (REFERENCE / "convergence.csv").open(encoding="utf-8", newline="") as handle:
        archived = {D(row["outer_radius_over_rh"]): D(row["k2_horizon"]) for row in csv.DictReader(handle)}
    if any(D(radius) not in archived for radius in RADII):
        raise ValueError("The packaged 48 r_h background comparison requires rows at 40, 44 and 48.")

    parent = ROOT / "benchmark_runs"
    parent.mkdir(exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix="p1_uncertainty_", dir=parent))
    seed = reference["background"]["initial_shot_from_archived_baseline"]
    baseline = plan[0]
    jobs = []
    for case in plan:
        settings_match = all(case["settings"][key] == baseline["settings"][key] for key in BACKGROUND_KEYS)
        case["shared_background"] = str(run / "baseline") if case is not baseline and settings_match else None
        case["background_seed"] = seed
        path = run / case["id"] / "request.json"
        numerics.atomic_json(path, case)
        jobs.append((case, path))
    print(f"{len(plan)} cases (including baseline and joint refinement). Run directory: {run}", flush=True)
    outcomes = {}
    try:
        run_batch(jobs[:1], 1, outcomes, len(jobs))
        if outcomes["baseline"] == 0:
            run_batch(jobs[1:], args.workers, outcomes, len(jobs))
    finally:
        target = write_csv(run, plan, outcomes, archived)
        print(f"CSV to upload: {target}", flush=True)
    return int(any(outcomes.get(case["id"]) != 0 for case in plan))


if __name__ == "__main__":
    raise SystemExit(main())
