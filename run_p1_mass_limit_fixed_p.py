"""Sample the low-mass Lü branch at fixed p and fit the measured M/r_h.

Place beside numerics.py, run_alpha_scan.py and run_p1_scan_validation.py.
Run: python run_p1_mass_limit_fixed_p.py --workers 6
"""
from __future__ import annotations

import argparse
from decimal import Decimal as D, localcontext
import hashlib
import json
from pathlib import Path
import sys

import numerics
import run_alpha_scan as backend
import run_p1_scan_validation as validation

ROOT = Path(__file__).resolve().parent
# A cubic fit to the previously resolved branch supplies grid locations only.
# The actual mass coordinate is measured from each converged background.
DESIGN_MASSES = ("0.003", "0.0008", "0.0002", "0.00005", "0.00001")
P_PREDICTOR = tuple(map(D, ("1.14328454", "-0.500513", "-0.07107368", "-0.00189505")))


def make_jobs():
    result = []
    with localcontext() as context:
        context.prec = 90
        for text in DESIGN_MASSES:
            mass = D(text)
            p = sum(c*mass**i for i, c in enumerate(P_PREDICTOR))
            alpha = D(".5")/p**2
            # Approximate the nearby regular branch at the short shooting radius.
            # The solver re-shoots delta at this p before extending the background.
            delta = D(".86510003294680519")+D("3.6")*(p-D("1.14882438434921564"))
            result.append(dict(
                id="mass_design_"+text.replace(".", "p"), grid_origin="fixed_p_near_endpoint",
                alpha_over_rh2=str(alpha), p=str(p), design_mass_over_rh=text,
                archived_seed={"radius":"6", "delta":str(delta)}, archived_k2="",
            ))
    return result


def endpoint_summary(out, jobs, rows):
    import mpmath as mp

    for row in rows:
        identity = row["point_id"]
        levels = []
        for case in validation.CASES:
            path = validation.case_path(out, {"id":identity}, case)/"case_result.json"
            if path.is_file():
                bg = validation.read_json(path)["background"]
                levels.append(D(bg["finite_radius_mass"])/D(row["p"]))
        if len(levels)==len(validation.CASES):
            row["mass_over_rh_refinement_spread"] = str(max(levels)-min(levels))
    validation.write_csv(out/"mass_limit_fixed_p_points.csv", rows)
    usable = sorted((r for r in rows if r["convergence"]=="converged_empirical"
                     and r["mode_screen"]=="resolved_nonzero_at_sample"
                     and D(r["mass_over_rh"])>D(r["mass_over_rh_refinement_spread"])),
                    key=lambda r:D(r["mass_over_rh"]))
    fits = []
    with mp.workdps(50):
        for count, degree in ((3,1),(4,1),(4,2),(5,2)):
            if len(usable)<count:
                continue
            points = usable[:count]
            masses = [mp.mpf(row["mass_over_rh"]) for row in points]
            scale = max(masses)
            matrix = mp.matrix([[(mass/scale)**order for order in range(degree+1)] for mass in masses])
            # First row of the least-squares map gives intercept weights.
            weights = (matrix.T*matrix)**-1 * matrix.T
            weight = weights[0,:]
            get = lambda column: mp.matrix([mp.mpf(row[column]) for row in points])
            response, residual = mp.qr_solve(matrix, get("lambda_over_rh5"))
            gap, _ = mp.qr_solve(matrix, get("sigma_min_over_sigma_max"))
            p, _ = mp.qr_solve(matrix, get("p"))
            propagated = mp.fsum(abs(weight[i])*mp.mpf(row["absolute_k2_uncertainty"])*2/3
                                 for i,row in enumerate(points))
            fits.append(dict(points=count, degree=degree, largest_mass_over_rh=str(scale),
                             lambda_over_rh5_intercept=str(response[0]), p_intercept=str(p[0]),
                             alpha_intercept=str(1/(2*p[0]**2)), sigma_ratio_intercept=str(gap[0]),
                             propagated_lambda_uncertainty=str(propagated), fit_residual=str(residual)))
    report = dict(
        usable_positive_mass_points=len(usable), planned_points=len(jobs),
        lowest_measured_mass_over_rh=usable[0]["mass_over_rh"] if usable else None,
        fits=fits, interpretation="Finite positive-mass numerical extrapolations. "
        "Compare the intercepts across fit windows and check the sample-wise matching gap. "
        "The propagated tidal sensitivity and extrapolation window dependence are distinct.",
    )
    numerics.atomic_json(out/"mass_limit_fixed_p_summary.json",report)
    return report


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--workers", type=int, default=6)
    cli.add_argument("--output", type=Path, default=Path.home()/"quadraticTLN-runs"/"mass_limit_fixed_p")
    cli.add_argument("--plan", action="store_true")
    args = cli.parse_args()
    if args.workers<1:
        cli.error("--workers must be at least 1.")
    jobs = make_jobs()
    for job in jobs:
        print(f"p={D(job['p']):.12f}  nominal M/r_h={job['design_mass_over_rh']}")
    if args.plan:
        return 0
    config = validation.read_json(ROOT/"scan_config.json")
    inputs = dict(jobs=jobs, config=config, backend=backend.backend_hash(),
                  validation_hash=hashlib.sha256(Path(validation.__file__).read_bytes()).hexdigest(),
                  source=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  python=sys.version)
    digest = hashlib.sha256(json.dumps(inputs,sort_keys=True).encode()).hexdigest()[:16]
    out = args.output.expanduser().resolve()/f"run_{digest}"
    out.mkdir(parents=True,exist_ok=True)
    print(f"Output: {out}",flush=True)
    with backend.acquire_run_lock(out/".fixed_p.lock"):
        numerics.atomic_json(out/"fixed_p_manifest.json",inputs)
        rows, failures, interrupted = validation.run_batch(out,jobs,config,args.workers,[])
        print(json.dumps(endpoint_summary(out,jobs,rows),indent=2),flush=True)
    return 130 if interrupted else int(bool(failures))


if __name__=="__main__":
    sys.exit(main())
