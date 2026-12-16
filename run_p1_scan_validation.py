"""Drop beside numerics.py and run: python run_p1_scan_validation.py --workers 6

Use --plan for the archived grid and --pilot for the low-alpha end, p=1 and
the high-alpha end. Repeat the same command to resume. See --help for options.
"""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal as D, getcontext
from functools import partial
from importlib.metadata import PackageNotFoundError, version
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
LU = "Lu_original_positive_mass_segment"
CASES = ("short_background", "long_background", "joint_refinement")
BG_LIMIT = "1e-24"
MATCH_LIMIT = "1e-45"
MATCH_RADIUS_LIMIT = "1e-15"
MODE_MARGIN = D(5)
NEAR_ALPHA = D("0.001")
getcontext().prec = 90

METHOD = {
    "coordinates": "rho=m2*r, p=m2*r_h, alpha_hat=1/(2*p^2), fixed physical r_h",
    "radii": "Default tidal radii are 40,44,48 times max(1,p) in rho. "
             "The short background ends at 48 times max(1,p); both long backgrounds at 56 times max(1,p). "
             "An original scan with a larger outer cutoff moves all these radii outward.",
    "reference": "Central k2=b/(2*p^5) from the longest tidal radius with joint refinement.",
    "uncertainty": "Absolute empirical budget: sum of tidal-endpoint, background-endpoint, "
                   "joint-refinement and matching-radius shifts. Tidal term uses the larger of the "
                   "last raw shift and the two extrapolated tails when the signed difference ratio "
                   "agrees within a factor of 3 with f(X)=X^(6-m2*M)*exp(-X). "
                   "Otherwise use the full three-radius envelope and flag the cutoff model. "
                   "This is a sensitivity estimate, not a rigorous bound.",
    "convergence": "All shooting, background, matching and reconstruction checks pass. "
                   "The last tidal shift is no larger than the preceding shift, "
                   "the absolute budget is <= atol+rtol*abs(k2), and the matching-radius shift is "
                   "<= 1e-15*(1+abs(k2)). The cutoff-model flag is reported independently.",
    "homogeneous_matrix": "[H_regular, -O_response, -O_decay1, -O_decay2] in the solver's KI "
                          "state at rho=6*p, with each column divided by its Euclidean norm. "
                          "The applied tide and growing massive modes are excluded.",
    "mode_screen": "sigma_min at the reference setting is compared with five times the largest "
                   "observed Frobenius change in the unit-column matrix over refinements at rho=6*p "
                   "(with a 1e-45 floor). This sampled numerical resolution screen cannot rule out "
                   "zeros between samples, beyond the scan or in other perturbation sectors. "
                   "A supplementary spectrum orthonormalizes the two three-column subspaces.",
    "plot_controls": "Analytic Schwarzschild controls represent the forced massless Einstein result. "
                     "No source-free massive-mode spectrum is inferred for those controls.",
}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows, columns=()):
    fields = list(dict.fromkeys([*columns, *(key for row in rows for key in row)]))
    temp = path.with_suffix(".tmp")
    with temp.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def show_progress(done, total, status):
    width = 26
    filled = width * done // total
    print(f"\r[{'#'*filled}{'-'*(width-filled)}] {done}/{total} {status:<95}",
          end="", flush=True)


def load_source(args):
    import run_alpha_scan as scan

    if args.from_config:
        config = read_json(ROOT / "scan_config.json")
        scan.validate_config(config)
        grid = scan.make_grid(config)
        rows = []
        for alpha in grid:
            selected = alpha > 0 and (
                config["selected_branch_p_min"] <= math.sqrt(.5 / alpha)
                <= config["selected_branch_p_max"]
            )
            rows.append({
                "alpha_over_rh2": str(alpha), "branch": LU,
                "status": "planned" if selected else "outside_selected_branch_segment",
            })
        return config, grid, rows, None
    if args.source:
        source = args.source.resolve()
        if source.is_file():
            source = source.parent
    else:
        candidates = []
        for manifest in (ROOT / "results").glob("*/run_manifest.json"):
            if not (manifest.parent / "summary.csv").is_file():
                continue
            old = read_json(manifest)
            if old["alpha_grid"] == scan.make_grid(old["configuration"]):
                candidates.append(manifest.parent)
        if len(candidates) != 1:
            raise ValueError("Specify --source results/run_... for the archived full scan. "
                             "Use --from-config if you have no archived summary.")
        source = candidates[0]
    manifest = read_json(source / "run_manifest.json")
    return manifest["configuration"], manifest["alpha_grid"], read_csv(source / "summary.csv"), source


def provenance(config, grid, rows, source):
    import run_alpha_scan as scan

    alpha_grid = sorted(D(str(alpha)) for alpha in grid)
    if not alpha_grid or len(set(alpha_grid)) != len(alpha_grid):
        raise ValueError("Expected an archived grid of unique alpha values.")
    lo, hi = (float(config[key]) for key in ("alpha_min", "alpha_max"))
    n_alpha, n_p = (int(config[key]) for key in ("alpha_grid_points", "hairy_grid_points"))
    p0, p1 = (float(config[key]) for key in ("selected_branch_p_min", "selected_branch_p_max"))
    uniform_alpha = {D(str(round(lo + (hi-lo)*i/(n_alpha-1), 14))) for i in range(n_alpha)}
    uniform_p = {D(str(round(.5/(p0 + (p1-p0)*i/(n_p-1))**2, 14))) for i in range(n_p)}
    full_grid = list(grid) == scan.make_grid(config)
    hairy = {}
    for row in rows:
        if row["branch"] != LU:
            continue
        alpha = D(row["alpha_over_rh2"])
        if alpha in hairy:
            raise ValueError(f"Duplicate archived Lü rows at alpha={alpha}.")
        hairy[alpha] = row
    if set(hairy) != set(alpha_grid):
        raise ValueError("Archived grid and Lü summary rows disagree.")
    points = []
    jobs = []
    for alpha in alpha_grid:
        row = hairy[alpha]
        status = row["status"]
        selected = alpha > 0 and status not in (
            "outside_selected_branch_segment", "no_hairy_branch_at_GR_point"
        )
        planned_origins = []
        if alpha in uniform_alpha:
            planned_origins.append("uniform_alpha")
        if alpha in uniform_p:
            planned_origins.append("uniform_p")
        if alpha == D(".5"):
            planned_origins.append("p=1_reference")
        origin = "+".join(planned_origins) if full_grid else "explicit_or_custom_grid"
        point = dict(alpha_over_rh2=str(alpha), grid_origin=origin or "unknown",
                     archived_lu_status=status,
                     archived_k2=row.get("k2_horizon", ""),
                     archived_boundary_shift=row.get("boundary_sensitivity_k2", ""),
                     archived_mass_over_rh=row.get("mass_over_rh", ""),
                     schwarzschild_control_k2="0")
        points.append(point)
        if not selected:
            continue
        job = {**point, "id": scan.point_name(float(alpha)),
               "p": str((D(".5") / alpha).sqrt())}
        if source:
            metadata_path = source / "points" / job["id"] / "background_metadata.json"
            if metadata_path.is_file():
                metadata = read_json(metadata_path)
                if (abs(D(metadata["horizon_radius"]) - D(job["p"])) < D("1e-65")
                        and 6 <= D(metadata["outer_radius"]) < 48
                        and abs(D(metadata["boundary_residual"])) <= D("1e-30")
                        and D(metadata["delta"]) > D("1e-8")):
                    job["archived_seed"] = dict(radius=metadata["outer_radius"],
                                                delta=metadata["delta"])
        jobs.append(job)
    if not jobs:
        raise ValueError("No numerical Lü points were selected.")
    pairs = []
    for lhs, rhs in zip(jobs, jobs[1:]):
        gap = D(rhs["alpha_over_rh2"]) - D(lhs["alpha_over_rh2"])
        if gap <= NEAR_ALPHA:
            pairs.append({
                "alpha_left": lhs["alpha_over_rh2"], "alpha_right": rhs["alpha_over_rh2"],
                "delta_alpha": str(gap), "left_origin": lhs["grid_origin"],
                "right_origin": rhs["grid_origin"], "left_archived_k2": lhs["archived_k2"],
                "right_archived_k2": rhs["archived_k2"],
            })
    return points, jobs, pairs


def case_settings(job, base, case):
    p = D(job["p"])
    scale = max(D(1), p)
    end = max(D(48), D(str(base["outer"])) + 8)
    short = case == CASES[0]
    refined = case == CASES[2]
    background = (end + (0 if short else 8)) * scale
    precision = max(base["digits"], 100, math.ceil(2 * float(background) / math.log(10)) + 40)
    return {
        **base,
        "digits": precision + (10 if refined else 0),
        "background_radius": str(background),
        "radii": [str((end - gap) * scale) for gap in ((8, 4, 0) if case == CASES[1] else (0,))],
        "epsilon_background": str(D(base["epsilon_background"]) / (2 if refined else 1)),
        "epsilon_tide": str(D(base["epsilon_tide"]) / (2 if refined else 1)),
        "horizon_order": base["horizon_order"] + (4 if refined else 0),
        "asymptotic_order": base["asymptotic_order"] + (4 if refined else 0),
        "integration_order": base["integration_order"] + (4 if refined else 0),
        "fraction": str(D(base["fraction"]) * (D(".625") if refined else 1)),
        "tidal_max_step": "0.125" if refined else "0.2",
        "background_horizon_order": 26 if refined else 22,
        "background_taylor_order": 38 if refined else 30,
        "shooting_tolerance": "1e-58" if refined else "1e-45",
    }


def match_matrix(mp, horizon, outer):
    return mp.matrix([[horizon[i, j] for j in range(3)] +
                      [-outer[i, j] for j in range(1, 4)] for i in range(6)])


def matrix_diagnostics(mp, matrix):
    unit = matrix.copy()
    for j in range(6):
        norm = mp.norm(unit[:, j])
        if not (mp.isfinite(norm) and norm > 0):
            raise ValueError(f"Zero or nonfinite matching basis column {j+1}.")
        unit[:, j] = unit[:, j] / norm
    values = list(mp.svd(unit, compute_uv=False))
    result = {
        "singular_values": [mp.nstr(value, 65) for value in values],
        "sigma_min_over_sigma_max": mp.nstr(values[-1] / values[0], 65),
        "normalized_matrix": [[mp.nstr(value, 65) for value in row] for row in unit.tolist()],
    }
    # Remove within-block basis conditioning without changing either span.
    columns = []
    for first in (0, 3):
        basis = []
        for j in range(first, first + 3):
            vector = unit[:, j]
            for _ in range(2):
                for previous in basis:
                    vector -= (previous.T * vector)[0] * previous
            norm = mp.norm(vector)
            if norm <= mp.mpf("1e-50"):
                result["subspace_basis_status"] = "rank_unresolved"
                return result
            basis.append(vector / norm)
        columns.extend(basis)
    block_unit = mp.matrix([[col[i] for col in columns] for i in range(6)])
    vals = list(mp.svd(block_unit, compute_uv=False))
    result["orthonormal_block_sigma_min_over_sigma_max"] = mp.nstr(vals[-1] / vals[0], 65)
    result["subspace_basis_status"] = "ok"
    return result


def driven_solution(mp, matrix, applied, p):
    try:
        coefficients = mp.lu_solve(matrix, applied)
    except ZeroDivisionError:
        return {"driven_status": "singular_forced_solve"}, None
    residual = mp.norm(matrix * coefficients - applied) / (1 + mp.norm(applied))
    status = "ok" if residual <= mp.mpf(MATCH_LIMIT) else "matching_residual_failed"
    return {
        "driven_status": status, "matching_residual": str(residual),
        "k2": str(coefficients[3] / (2*p**5)),
    }, coefficients


def run_case(request_path):
    import numerics

    request = read_json(request_path)
    case, settings = request["case"], request["settings"]
    work = request_path.parent
    progress = numerics.Progress(work / "progress.json")
    progress.set("loading KI operators", .01)
    operator = numerics.import_operators(work)
    q, mp = operator.q, operator.mp
    mp.mp.dps = settings["digits"]
    p = mp.sqrt(mp.mpf(".5") / mp.mpf(request["alpha_over_rh2"]))
    numerics.BACKGROUND_HORIZON_ORDER = settings["background_horizon_order"]
    numerics.BACKGROUND_TAYLOR_ORDER = settings["background_taylor_order"]
    numerics.root_near = partial(numerics.root_near, tol=settings["shooting_tolerance"])
    progress.set("background shooting", .03)
    original_integrator = q.bg.integrate
    try:
        rows, metadata = numerics.solve_background(
            operator, p, mp.mpf(settings["background_radius"]), settings, work,
            progress, seed=request.get("seed"),
        )
    except (RuntimeError, ArithmeticError):
        if not request.get("seed"):
            raise
        # Restart from the vetted p=1 continuation if the inherited shot fails.
        failure_checkpoint = work / "background_checkpoint.json"
        if failure_checkpoint.exists():
            failure_checkpoint.replace(work / "seed_failure_checkpoint.json")
        q.bg.integrate = original_integrator
        print("Seeded shooting failed. Retrying from the p=1 branch anchor.", flush=True)
        rows, metadata = numerics.solve_background(
            operator, p, mp.mpf(settings["background_radius"]), settings, work, progress
        )
    if abs(D(metadata["boundary_residual"])) > D(settings["shooting_tolerance"]):
        raise RuntimeError("Final shot exceeds the requested residual tolerance.")
    q.metadata, q.records = metadata, rows

    import endpoints

    progress.set("endpoint series", .26)
    horizon = endpoints.build_horizon(order=settings["horizon_order"])
    asymptotic = endpoints.build_asym(
        order=settings["asymptotic_order"] + 4, mass=metadata["finite_radius_mass"]
    )

    import solve_matching as solver
    import verify_and_reconstruct as verify

    solver.HORIZON, solver.ASY = horizon, asymptotic
    solver.ANORM = mp.mpf(metadata["A_infinity_estimate"])
    solver.lc.RADII = [mp.mpf(row["r"]) for row in rows]
    solver.lc.series.cache_clear()
    solver.integrate = partial(solver.integrate, maxstep=settings["tidal_max_step"])
    solver.PROGRESS_HOOK = progress.integration
    match, epsilon = 6*p, p*mp.mpf(settings["epsilon_tide"])
    order, fraction = settings["integration_order"], settings["fraction"]
    progress.base, progress.width = .33, .17
    progress.set("regular horizon integration", .33)
    H, horizon_data = solver.get_horizon(str(match), str(epsilon), order, fraction)
    results = []
    for index, radius in enumerate(settings["radii"]):
        progress.width = .39 / len(settings["radii"])
        progress.base = .50 + index*progress.width
        progress.set(f"outer integration {index+1}/{len(settings['radii'])}", progress.base)
        start = mp.mpf(radius)
        initial = endpoints.asym_value(asymptotic, start, settings["asymptotic_order"])
        O, _, _ = solver.integrate(
            start, match, initial, order=order, fraction=fraction,
            targets=[match, "8", "10", "12", "16", "20", "24", start],
        )
        matrix = match_matrix(mp, H, O)
        spectrum = matrix_diagnostics(mp, matrix)
        solution, coefficients = driven_solution(mp, matrix, O[:, 0], p)
        entry = dict(tidal_radius_internal=radius, matching_radius_over_rh="6",
                     **spectrum, **solution)
        if coefficients is not None:
            residuals = []
            for location in (p*mp.mpf("1.1"), 3*p, match):
                record = min(horizon_data["records"], key=lambda rec: abs(mp.mpf(rec["r"]) - location))
                state = (H if location == match else mp.matrix(record["basis"])) * coefficients[:3, :]
                checked = verify.reconstruct_at(mp.mpf(record["r"]), state)
                residuals.append(mp.mpf(checked["original_equation_checks"]["maximum_normalized"]))
            maximum = max(residuals)
            entry["original_equation_residual"] = str(maximum)
            if maximum > mp.mpf(BG_LIMIT):
                entry["driven_status"] = "original_equation_residual_failed"
        results.append(entry)
        numerics.atomic_json(work / f"radius_{index+1}.json", entry)

    if case == CASES[2]:
        progress.base, progress.width = .89, .045
        progress.set("shifted matching radius, horizon basis", .89)
        H8, _, _ = solver.integrate(match, 8*p, H, order=order, fraction=fraction)
        progress.base = .935
        progress.set("shifted matching radius, outer basis", .935)
        O8, _, _ = solver.integrate(match, 8*p, O, order=order, fraction=fraction)
        matrix = match_matrix(mp, H8, O8)
        solution, _ = driven_solution(mp, matrix, O8[:, 0], p)
        results.append(dict(tidal_radius_internal=radius, matching_radius_over_rh="8",
                            **matrix_diagnostics(mp, matrix), **solution))
    numerics.atomic_json(work / "case_result.json",
                         {"background": metadata, "settings": settings, "spectra": results})
    progress.set("complete", 1)


def significant_digits(value, error):
    if not value or error <= 0:
        return 0, ""
    for digits in range(18, 0, -1):
        place = D(1).scaleb(value.adjusted() - digits + 1)
        low = (value-error).quantize(place)
        high = (value+error).quantize(place)
        if low == high:
            return digits, str(low)
    return 0, ""


def matrix_distance(lhs, rhs):
    return sum((D(x)-D(y))**2 for a, b in zip(lhs, rhs) for x, y in zip(a, b)).sqrt()


def summarize_point(job, stages, failed):
    summary = {key: value for key, value in job.items() if key not in ("id", "archived_seed")}
    summary.update(point_id=job["id"], convergence="failed" if failed else "pending",
                   failed_stage=failed or "", mode_screen="unresolved")
    spectra = []
    for name, case in stages.items():
        metadata = case["background"]
        for entry in case["spectra"]:
            flat = {key: value for key, value in entry.items()
                    if key not in ("singular_values", "normalized_matrix")}
            if "tidal_radius_internal" in flat:
                flat["tidal_radius_over_rh"] = str(D(flat["tidal_radius_internal"])/D(job["p"]))
            spectra.append({
                "alpha_over_rh2": job["alpha_over_rh2"], "p": job["p"], "case": name,
                **flat, **{f"sigma_{i}": val for i, val in enumerate(entry["singular_values"], 1)},
                "background_radius_internal": metadata["outer_radius"],
                "mass_internal": metadata["finite_radius_mass"], "delta": metadata["delta"],
                "background_residual": metadata["maximum_background_residual"],
                "shooting_residual": metadata["boundary_residual"],
                "working_digits": metadata["working_digits"],
            })
    if set(stages) != set(CASES):
        return summary, spectra

    short, long, refined = (stages[name]["spectra"] for name in CASES)
    central, shifted = refined
    p = D(job["p"])
    metadata = stages[CASES[2]]["background"]
    mass = D(metadata["finite_radius_mass"])
    matrix = central["normalized_matrix"]
    drift = max(matrix_distance(entry["normalized_matrix"], matrix) for entry in [short[0], *long])
    values = [D(value) for value in central["singular_values"]]
    mode_threshold = MODE_MARGIN * max(drift, D("1e-45"))
    screen = ("resolved_nonzero_at_sample"
              if values[-1] > mode_threshold and central["subspace_basis_status"] == "ok"
              else "candidate_or_unresolved")
    summary.update(
        mass_over_rh=str(mass/p), delta=metadata["delta"],
        sigma_min_over_sigma_max=central["sigma_min_over_sigma_max"],
        sigma_min_over_sigma_max_shifted=shifted["sigma_min_over_sigma_max"],
        orthonormal_block_sigma_min_over_sigma_max=central.get("orthonormal_block_sigma_min_over_sigma_max", ""),
        **{f"sigma_{i}": value for i, value in enumerate(central["singular_values"], 1)},
        matching_matrix_drift_frobenius=str(drift), mode_screen_threshold=str(mode_threshold),
        mode_screen=screen,
    )
    if any(entry["driven_status"] != "ok" for entry in [*short, *long, *refined]):
        summary.update(convergence="driven_residual_or_singularity", mode_screen="candidate_or_unresolved")
        return summary, spectra

    k = D(central["k2"])
    k_short = D(short[0]["k2"])
    k_a, k_b, k_c = (D(entry["k2"]) for entry in long)
    x = [D(entry["tidal_radius_internal"]) for entry in long]
    mass_long = D(stages[CASES[1]]["background"]["finite_radius_mass"])
    f = [((6-mass_long)*radius.ln() - radius).exp() for radius in x]
    d1, d2 = k_b-k_a, k_c-k_b
    expected = (f[1]-f[0])/(f[2]-f[1])
    ratio = d1/d2 if d2 else None
    endpoint_model = ratio is not None and expected/3 <= ratio <= expected*3
    if endpoint_model:
        extrapolations = [k_b+d1*f[1]/(f[0]-f[1]), k_c+d2*f[2]/(f[1]-f[2])]
        tidal = max(abs(d2), *(abs(limit-k_c) for limit in extrapolations))
    else:
        tidal = max(abs(k_c-k_a), abs(d1), abs(d2))
    background = abs(k_c-k_short)
    joint = abs(k-k_c)
    match = abs(k-D(shifted["k2"]))
    uncertainty = tidal+background+joint+match
    settings = stages[CASES[2]]["settings"]
    limit = D(settings["absolute_tolerance"]) + abs(k)*D(settings["relative_tolerance"])
    converged = (uncertainty <= limit and abs(d2) <= abs(d1)
                 and match <= D(MATCH_RADIUS_LIMIT)*(1+abs(k)))
    supported, rounded = significant_digits(k, uncertainty)
    archived = summary.get("archived_k2")
    summary.update(
        convergence="converged_empirical" if converged else "needs_refinement",
        k2_horizon=str(k), lambda_over_rh5=str(2*k/3), Lambda_E=str((2*k/3)/(mass/p)**5),
        absolute_k2_uncertainty=str(uncertainty), relative_k2_uncertainty=str(uncertainty/abs(k)) if k else "",
        u_tidal=str(tidal), u_background=str(background), u_joint=str(joint), u_match=str(match),
        convergence_threshold=str(limit), shared_rounded_digits=supported, rounded_k2=rounded,
        tidal_ratio_observed=str(ratio) if ratio is not None else "",
        tidal_ratio_expected=str(expected), cutoff_model_consistent=endpoint_model,
        tidal_differences_decrease=abs(d2) <= abs(d1),
        signed_k2_change_from_archive=str(k-D(archived)) if archived else "",
    )
    return summary, spectra


def write_results(out, jobs, stage_data, failures, pairs):
    rows, spectra = [], []
    for job in sorted(jobs, key=lambda item: D(item["alpha_over_rh2"])):
        point, runs = summarize_point(job, stage_data[job["id"]], failures.get(job["id"]))
        rows.append(point)
        spectra.extend(runs)
    write_csv(out / "p1_scan_points.csv", rows)
    write_csv(out / "p1_matching_spectra.csv", spectra, ("alpha_over_rh2", "p", "case"))
    by_alpha = {row["alpha_over_rh2"]: row for row in rows}
    for pair in pairs:
        for side in ("left", "right"):
            row = by_alpha.get(pair[f"alpha_{side}"], {})
            pair[f"k2_{side}"] = row.get("k2_horizon", "")
            pair[f"u_k2_{side}"] = row.get("absolute_k2_uncertainty", "")
        if pair["k2_left"] and pair["k2_right"]:
            left, right = D(pair["k2_left"]), D(pair["k2_right"])
            pair["abs_k2_difference"] = str(abs(right-left))
            budget = D(pair["u_k2_left"]) + D(pair["u_k2_right"])
            pair["k2_uncertainty_intervals_overlap"] = abs(right-left) <= budget
    write_csv(out / "p1_near_pairs.csv", pairs,
              ("alpha_left", "alpha_right", "delta_alpha", "left_origin", "right_origin"))
    return rows


def plots(out, rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    ax_k, ax_mode, ax_u, ax_low = axes.flat
    plotted = [row for row in rows if row.get("k2_horizon")]
    good = [row for row in plotted if row["convergence"] == "converged_empirical"]
    review = [row for row in plotted if row["convergence"] != "converged_empirical"]
    for subset, color, label in [(good, "#176D83", "Converged"), (review, "#C55B19", "Needs refinement")]:
        if not subset:
            continue
        x = [float(row["alpha_over_rh2"]) for row in subset]
        err = [float(row["absolute_k2_uncertainty"]) for row in subset]
        ax_k.errorbar(x, [float(row["k2_horizon"]) for row in subset], yerr=err, fmt="o",
                      ms=3.5, capsize=2, color=color, label=label)
        ax_u.scatter(x, err, s=14, color=color)
    if plotted:
        ax_k.legend()
        ax_u.plot([float(row["alpha_over_rh2"]) for row in plotted],
                  [float(row["convergence_threshold"]) for row in plotted],
                  color="0.35", ls="--", label="Convergence tolerance")
        ax_u.legend()
        low = [row for row in plotted if float(row["alpha_over_rh2"]) < .44]
        for origin, marker, color, label in [
            ("uniform_alpha", "o", "#176D83", "Uniform $\\hat{\\alpha}$"),
            ("uniform_p", "s", "#8A4D93", "Uniform $p$"),
        ]:
            group = [row for row in low if origin in row["grid_origin"]]
            if group:
                ax_low.errorbar([float(row["alpha_over_rh2"]) for row in group],
                                [float(row["k2_horizon"]) for row in group],
                                yerr=[float(row["absolute_k2_uncertainty"]) for row in group],
                                fmt=marker, ms=5, mfc="none", color=color, capsize=2, label=label)
        if ax_low.has_data():
            ax_low.legend()
    resolved = [row for row in rows if row.get("sigma_min_over_sigma_max")]
    for key, style, color, label in [
        ("sigma_min_over_sigma_max", "o", "#176D83", "$r_m/r_h=6$"),
        ("sigma_min_over_sigma_max_shifted", "x", "#C55B19", "$r_m/r_h=8$"),
        ("orthonormal_block_sigma_min_over_sigma_max", ".", "#8A4D93", "Orthonormal blocks, $r_m/r_h=6$"),
    ]:
        group = [row for row in resolved if row.get(key) and float(row[key]) > 0]
        if group:
            ax_mode.plot([float(row["alpha_over_rh2"]) for row in group],
                         [float(row[key]) for row in group], style, ms=4, color=color, label=label)
    flagged = [row for row in resolved if row["mode_screen"] != "resolved_nonzero_at_sample"]
    if flagged:
        ax_mode.scatter([float(row["alpha_over_rh2"]) for row in flagged],
                        [max(float(row["sigma_min_over_sigma_max"]), 1e-50) for row in flagged],
                        marker="v", facecolors="none", edgecolors="#BF2A37", s=50,
                        label="Candidate or unresolved")
    if ax_mode.has_data():
        ax_mode.set_yscale("log")
        ax_mode.legend(fontsize=8)
    if ax_u.has_data() and any(float(row["absolute_k2_uncertainty"]) > 0 for row in plotted):
        ax_u.set_yscale("log")
    for ax, title, label in [
        (ax_k, "Lü branch", r"$k_2^{(r_h)}$"),
        (ax_mode, "Source-free matching", r"$\sigma_{\min}/\sigma_{\max}$"),
        (ax_u, "Per-point numerical sensitivity", r"Absolute uncertainty in $k_2^{(r_h)}$"),
        (ax_low, "Low-alpha grid spacing", r"$k_2^{(r_h)}$"),
    ]:
        ax.set(title=title, xlabel=r"$\hat{\alpha}$", ylabel=label)
        ax.grid(alpha=.22)
    fig.savefig(out / "p1_scan_diagnostics.png", dpi=180)
    plt.close(fig)


def case_path(out, job, name):
    return out / "points" / job["id"] / name


def run_batch(out, jobs, config, workers, pairs):
    import numerics

    stages = {job["id"]: {} for job in jobs}
    failures, active = {}, {}
    for job in jobs:
        for name in CASES:
            done = case_path(out, job, name) / "case_result.json"
            if done.exists():
                stages[job["id"]][name] = read_json(done)
    pending = [job for job in jobs if len(stages[job["id"]]) < len(CASES)]
    resumed = sum(len(value) for value in stages.values())
    total = len(jobs)*len(CASES)
    print(f"Starting {len(pending)} points with work remaining ({resumed}/{total} cases cached).")
    env = os.environ.copy()
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[key] = "1"
    # Checkpoint CSVs are written by the parent, including after interruption.
    rows = write_results(out, jobs, stages, failures, pairs)
    finished = resumed

    def launch(job):
        point_stages = stages[job["id"]]
        name = next(name for name in CASES if name not in point_stages)
        parent = case_path(out, job, name)
        parent.mkdir(parents=True, exist_ok=True)
        work = Path(tempfile.mkdtemp(prefix="attempt_", dir=parent))
        seed = job.get("archived_seed")
        if CASES[0] in point_stages:
            metadata = point_stages[CASES[0]]["background"]
            seed = dict(radius=metadata["outer_radius"], delta=metadata["delta"])
        request = work / "request.json"
        numerics.atomic_json(request, dict(
            alpha_over_rh2=job["alpha_over_rh2"], seed=seed, case=name,
            settings=case_settings(job, config["numerics"], name),
        ))
        with (work / "worker.log").open("w", encoding="utf-8") as log:
            process = subprocess.Popen(
                [sys.executable, "-u", str(Path(__file__).resolve()), "--worker-case", str(request)],
                cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, env=env,
            )
        active[job["id"]] = (job, name, work, process, time.monotonic())

    interrupt = False
    try:
        while pending or active:
            while pending and len(active) < workers:
                launch(pending.pop(0))
            for identity, (job, name, work, process, _) in list(active.items()):
                code = process.poll()
                if code is None:
                    continue
                del active[identity]
                result = work / "case_result.json"
                if code == 0 and result.is_file():
                    stages[identity][name] = read_json(result)
                    numerics.atomic_json(case_path(out, job, name) / "case_result.json", stages[identity][name])
                    finished += 1
                    if len(stages[identity]) < len(CASES):
                        pending.insert(0, job)
                else:
                    failures[identity] = f"{name}: {work.relative_to(out)}/worker.log"
                    finished += len(CASES) - len(stages[identity])
                    print(f"\nFailed at alpha={job['alpha_over_rh2']}. {failures[identity]}", flush=True)
                rows = write_results(out, jobs, stages, failures, pairs)
            labels = []
            for job, name, work, _, started in list(active.values())[:3]:
                path = work / "progress.json"
                progress = read_json(path) if path.exists() else {}
                minutes = (time.monotonic() - started) / 60
                labels.append(f"a={float(job['alpha_over_rh2']):.5f} {name.split('_')[0]} "
                              f"{100*progress.get('fraction', 0):.0f}%/{max(0, minutes):.1f}m")
            if len(active) > 3:
                labels.append(f"+{len(active)-3} workers")
            show_progress(finished, total, " | ".join(labels))
            if active:
                time.sleep(3)
    except KeyboardInterrupt:
        interrupt = True
    finally:
        for _, _, _, process, _ in active.values():
            if process.poll() is None:
                process.terminate()
        for _, _, _, process, _ in active.values():
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()
        print()
    return rows, failures, interrupt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source_group = parser.add_mutually_exclusive_group()
    source_group.add_argument("--source", type=Path, help="Archived run folder or its summary.csv.")
    source_group.add_argument("--from-config", action="store_true", help="Recreate the default grid when the archive is unavailable.")
    parser.add_argument("--workers", type=int, default=min(6, os.cpu_count() or 1))
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--pilot", action="store_true", help="Run first, nearest to p=1, and last Lü points.")
    selection.add_argument("--alpha", nargs="+", help="Run exact archived alpha values (see --plan).")
    parser.add_argument("--plan", action="store_true", help="Check and print run plan without computing.")
    parser.add_argument("--output", type=Path, default=ROOT / "p1_scan_validation")
    parser.add_argument("--no-plot", action="store_true")
    parser.add_argument("--worker-case", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker_case:
        run_case(args.worker_case)
        return 0
    if args.workers < 1:
        parser.error("--workers must be positive.")
    import numerics
    import run_alpha_scan as scan

    config, grid, archived, source = load_source(args)
    points, all_jobs, pairs = provenance(config, grid, archived, source)
    jobs = all_jobs.copy()
    if args.pilot:
        anchor = min(jobs, key=lambda job: abs(D(job["p"])-1))
        ids = {jobs[0]["id"], anchor["id"], jobs[-1]["id"]}
        jobs = [job for job in jobs if job["id"] in ids]
    if args.alpha:
        selected = {D(value) for value in args.alpha}
        jobs = [job for job in jobs if D(job["alpha_over_rh2"]) in selected]
        missing = selected - {D(job["alpha_over_rh2"]) for job in jobs}
        if missing:
            parser.error(f"Alpha values absent from the numerical Lü scan: {sorted(missing)}")
    jobs.sort(key=lambda item: abs(D(item["p"])-1))
    counts = dict(
        unique_alpha=len(points), analytic_controls_on_grid=len(points),
        numerical_lu_planned=len(all_jobs),
        numerical_lu_previously_reported=sum(bool(job["archived_k2"]) for job in all_jobs),
        numerical_lu_selected=len(jobs), adjacent_pairs_within_0p001=len(pairs),
    )
    print(f"Input: {source if source else ROOT / 'scan_config.json'}")
    print(f"{len(points)} unique alpha values, {len(all_jobs)} numerical Lü points, "
          f"{len(points)} analytic Schwarzschild controls. Selected: {len(jobs)} points.", flush=True)
    if args.plan:
        for job in sorted(jobs, key=lambda item: D(item["alpha_over_rh2"])):
            print(f"{job['alpha_over_rh2']:>16}  {job['grid_origin']:<34}"
                  f" seed={'archived' if job.get('archived_seed') else 'continuation'}")
        for pair in pairs:
            print(f"Close pair {pair['alpha_left']} / {pair['alpha_right']}"
                  f" ({pair['left_origin']}, {pair['right_origin']})")
        return 0
    dependencies = ["mpmath", "sympy", "numpy"]
    package_versions = {}
    for package in [*dependencies, "matplotlib"]:
        try:
            package_versions[package] = version(package)
        except PackageNotFoundError:
            if package in dependencies or not args.no_plot:
                parser.error(f"{package} is missing. Activate quadraticTLN and use the existing install_dependencies.py.")
    manifest = {
        "archived_source": str(source) if source else None,
        "backend_hash": scan.backend_hash(),
        "runner_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "config": config, "counts": counts, "methods": METHOD, "jobs": jobs,
        "residual_limits": {"background_and_original_equations": BG_LIMIT,
                            "linear_matching": MATCH_LIMIT, "matching_radius_factor": MATCH_RADIUS_LIMIT},
        "python": sys.version, "packages": package_versions, "stages": CASES,
    }
    signature = hashlib.sha256(json.dumps(manifest, sort_keys=True).encode()).hexdigest()[:16]
    out = args.output.resolve() / f"run_{signature}"
    out.mkdir(parents=True, exist_ok=True)
    print(f"Output: {out}", flush=True)
    with scan.acquire_run_lock(out / ".validation.lock"):
        write_csv(out / "p1_grid.csv", points)
        numerics.atomic_json(out / "p1_run_manifest.json", manifest)
        rows, failures, interrupt = run_batch(out, jobs, config, args.workers, pairs)
        diagnostic_rows = [row for row in rows if row.get("sigma_min_over_sigma_max")]
        weakest = min(diagnostic_rows, key=lambda row: D(row["sigma_min_over_sigma_max"]), default=None)
        report = {
            "smallest_central_sigma_ratio": None if weakest is None else {
                "alpha_over_rh2": weakest["alpha_over_rh2"],
                "sigma_min_over_sigma_max": weakest["sigma_min_over_sigma_max"],
            },
            **counts, "interrupted": interrupt, "worker_failures": failures,
            "points_with_k2_and_uncertainty": sum(bool(row.get("k2_horizon")) for row in rows),
            "points_converged": sum(row["convergence"] == "converged_empirical" for row in rows),
            "points_with_central_spectrum": sum(bool(row.get("sigma_6")) for row in rows),
            "mode_screen_flagged": [row["alpha_over_rh2"] for row in rows
                                    if row.get("sigma_6") and row["mode_screen"] != "resolved_nonzero_at_sample"],
            "cutoff_model_flagged": [row["alpha_over_rh2"] for row in rows
                                      if row.get("cutoff_model_consistent") is False],
        }
        numerics.atomic_json(out / "p1_scan_report.json", report)
        if not args.no_plot:
            plots(out, rows)
        print(json.dumps(report, indent=2), flush=True)
    return 130 if interrupt else int(bool(failures))


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, OSError, RuntimeError) as exc:
        raise SystemExit(str(exc)) from exc
