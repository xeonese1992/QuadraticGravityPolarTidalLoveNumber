"""Referee DX14533 §§3.2 and 3.4: Schwarzschild bifurcation of the electric l=2 TLN.

Place beside numerics.py and scan_config.json in QuadraticTLN_alpha_scan.

    python run_schwarzschild_bifurcation.py --linear-only
    python run_schwarzschild_bifurcation.py --workers 6
    python run_schwarzschild_bifurcation.py --pilot --workers 2
    python run_schwarzschild_bifurcation.py --p 0.877 0.878 0.880 --workers 6

IPython: %run run_schwarzschild_bifurcation.py --workers 6
Requires the scan dependencies and SciPy (python -m pip install scipy).
Radii in this file are rho=m2*r unless marked as ratios to r_h.
Mode convention: Lu, Perkins, Pope and Stelle, arXiv:1704.05493.

Results under results/bifurcation/run_<hash>/:
  first_order.json        Merger, first-order slope and numerical controls
  bifurcation_points.csv  Nonlinear results, singular values and sensitivities
  bifurcation_fits.csv    Slope and scaling fits over nested near-merger windows
  bifurcation.png        Love number vs alpha_hat and k2/delta vs delta

Repeat the same command to reuse completed cases and shooting checkpoints.
The default six points fully test the linear coefficient against possible
quadratic leading behavior, while the two-point pilot checks the workflow.
The uncertainties are empirical differences between the recorded controls.

The semi-analytic check uses Schwarzschild f=1-p/rho and normalizes its
static spherical Lichnerowicz mode by epsilon=delta, where B'(p)=(1+delta)/p.
Let U,Z,V be the derivatives with respect to delta of R^t_t, (R^t_t)',
R^rho_rho on Schwarzschild. The linearized spherical equations are solved
by two-sided shooting. The unused radial equation supplies the far-end
constraint and an independent residual. The horizon remains at rho=p.
Any change of p along the branch contributes a pure Schwarzschild tangent
at this order, whose Love number is identically zero.

For the tide, Y0=(rho*(rho-p), rho**2-p**2/2, 0, 0, 0, 0).
Writing L=L0+delta*L1 gives Y1'=L0*Y1+L1*Y0. The archived exact
Schwarzschild decoupling identity gives the massless variable
w1=Y1[:2]-D*Y1[2:], so w1'=L_GR*w1+[I,-D]*L1*Y0. This projection removes
the unknown first-order massive response from the calculation. In the
Schwarzschild tide/response basis, variation of constants gives

    db1/drho = (-Y0[1],Y0[0]) * [I,-D]*L1*Y0 / det(T,R)
    det(T,R) = -5*M/(2*rho*(rho-p)),  M=p/2.

The horizon contribution vanishes: D and the regular state are finite there,
and the inverse-basis response row is O(rho-p). The determinant follows
from the Schwarzschild Wronskian and the unit rho**(-3) response. Subtract
the infinitesimal asymptotic mass shift before forming L1; its exact
particular solution is the derivative of the pure Schwarzschild tide in M,
and contributes no Love number. Time is normalized at infinity. The
prediction is k2^(r_h)=delta*b1/(2*p_star**5)+O(delta**2). The source is
obtained by symbolic differentiation of the archived operator, with no
finite differencing of nonlinear TLNs and no fitted hairy metric.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import pickle
import subprocess
import sys
import threading
import time

import numerics
from run_alpha_scan import acquire_run_lock, backend_hash, validate_config

ROOT = Path(__file__).resolve().parent
DEFAULT_OFFSETS = (.010, .006, .003, .0015, .0007, .0003)


def curvature_rhs(r, y, p):
    u, z, v = y
    f = (r - p) / r
    a = p / (r * (r - p))
    c = p / r**2 + 2*f/r
    vp = a*(u-v)/2 - (u+3*v)/r
    zp = (u - c*z + f*a*a*(u-v)/2 - f*a*(u+3*v)/r)/f
    return z, zp, vp


def radial_residual(r, y, p):
    u, z, v = y
    f = (r - p) / r
    fp = p/r**2
    a = fp/f
    ap = -a*(2/r+a)
    w = -(u+v)/2
    vp = curvature_rhs(r, y, p)[2]
    vpp = -ap*(v-u)/2 - a*(vp-z)/2 - (z+3*vp)/r + (u+3*v)/r**2
    box = f*vpp + (fp+2*f/r)*vp - f*a*a*(v-u)/2 - 4*f*(v-w)/r**2
    return box - v + 2*fp*(u-w)/r


def horizon_mode(p, order):
    """Frobenius for x*d(U,xZ,V)/dx = C(x)*(U,xZ,V)/(p+x)^2."""
    import numpy as np
    c = [
        np.array([[0,p*p,0],[p*p/2,0,-p*p/2],[p*p/2,0,-p*p/2]]),
        np.array([[0,2*p,0],[p**3-p,-p,-3*p],[-p/2,0,-7*p/2]]),
        np.array([[0,1,0],[3*p*p,-1,0],[-1,0,-3]]),
        np.array([[0,0,0],[3*p,0,0],[0,0,0]]),
        np.array([[0,0,0],[1,0,0],[0,0,0]]),
    ]
    coefficients = [np.array([1., 0., 1.])/p**2]
    for n in range(1, order+1):
        rhs = sum(c[k] @ coefficients[n-k] for k in range(1, min(n,4)+1))
        rhs -= 2*p*(n-1)*coefficients[n-1]
        if n >= 2:
            rhs -= (n-2)*coefficients[n-2]
        coefficients.append(np.linalg.solve(n*p*p*np.eye(3)-c[0], rhs))

    def evaluate(x):
        u, xz, v = np.polynomial.polynomial.polyval(x, np.asarray(coefficients))
        return np.array([u, xz/x, v])

    return evaluate


def lichnerowicz_mode(far, match, start, order, rtol):
    import numpy as np
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq

    def integrate(fun, interval, initial):
        sol = solve_ivp(fun, interval, initial, method="DOP853", rtol=rtol,
                        atol=rtol*.025, dense_output=True, max_step=.35)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.sol

    def shots(p):
        horizon = horizon_mode(p, order)
        inner = integrate(lambda r,y: curvature_rhs(r,y,p),
                          (p+start,match), horizon(start))
        z = -1-(1+p/2)/far
        v = -radial_residual(far,(1,z,0),p)/radial_residual(far,(0,0,1),p)

        def scaled_rhs(r, y):
            return np.asarray(curvature_rhs(r,y,p))+y

        outer = integrate(scaled_rhs,(far,match),(1,z,v))
        return horizon, inner, outer

    def mismatch(p):
        _, inner, outer = shots(p)
        a, b = inner(match), outer(match)
        return (a[1]*b[0]-a[0]*b[1])/(np.linalg.norm(a)*np.linalg.norm(b))

    p = brentq(mismatch,.870,.883,xtol=5e-15)
    horizon, inner, outer = shots(p)
    a, b = inner(match), outer(match)
    normalization = a[0]/b[0]

    def mode(r):
        if r < p+start:
            return horizon(r-p)
        if r <= match:
            return inner(r)
        return normalization*math.exp(match-r)*outer(r)

    diagnostics = {
        "match_Z_over_U_difference": float(a[1]/a[0]-b[1]/b[0]),
        "match_V_over_U_difference": float(a[2]/a[0]-b[2]/b[0]),
        "max_relative_radial_constraint": float(max(
            abs(radial_residual(r,mode(r),p))/max(abs(mode(r)))
            for r in np.linspace(p+.025,far,80)
        )),
    }
    if max(abs(value) for value in diagnostics.values()) > max(1e-8,100*rtol):
        raise RuntimeError(f"Lichnerowicz matching / radial constraint failed: {diagnostics}")
    return p, mode, diagnostics


def make_source(workdir):
    import sympy as sp

    op = numerics.import_operators(workdir)
    cache = workdir/"results/schwarzschild_asymptotic_operators.pkl"
    with cache.open("rb") as file:
        schw = pickle.load(file)
    r, a, b, ap, bp, mu, bpp = op.keys
    p = sp.Symbol("p", positive=True)
    f = 1-p/r
    projection = sp.eye(2).row_join(-schw["D"].subs(schw["M"],p/2))
    t = sp.Matrix([r*(r-p),r*r-p*p/2,0,0,0,0])
    # A massless Schwarzschild source occupies only the first two columns.
    varying = op.q.LREG[:,:2]*t[:2,:]
    inputs = (a,b,ap,bp,bpp)
    at_schw = dict(zip((*inputs,mu),(f,f,sp.diff(f,r),sp.diff(f,r),sp.diff(f,r,2),1)))
    response_row = sp.Matrix([[-t[1],t[0]]])*projection * (-4*r*(r-p)/(5*p))
    gradients = []
    for variable in inputs:
        partial = varying.diff(variable).subs(at_schw, simultaneous=True).applyfunc(sp.cancel)
        gradients.append(sp.factor((response_row*partial)[0]))
    return sp.lambdify((r,p),gradients,"numpy",cse=True)


def linear_run(source, *, far, cutoff, match, start, order, eps, rtol):
    import numpy as np
    from scipy.integrate import quad, solve_ivp

    p, mode, checks = lichnerowicz_mode(far,match,start,order,rtol)
    # Bh = B1+2*M1/r = -integral_r^infty s^2 U ds / r.
    # J = (log(A/B))_1 = -integral_r^infty s(V-U)/f ds.
    # Integrate from a radius well beyond the response quadrature cutoff.
    def metric_rhs(r, _):
        u, _, v = mode(r)
        f = (r-p)/r
        return r*r*u, r*(v-u)/f

    metric = solve_ivp(metric_rhs,(far,p+eps),(0.,0.),method="DOP853",
                       rtol=rtol,atol=rtol*1e-9,max_step=.25,dense_output=True)
    if not metric.success:
        raise RuntimeError(metric.message)

    def hair(r):
        u,z,v = mode(r)
        f = (r-p)/r
        fp = p/r**2
        integral,j = metric.sol(r)
        bh = integral/r
        bhp = r*u-bh/r
        bhpp = r*z+2*bh/r**2
        ah = bh+f*j
        ahp = r*v-bh/r+fp*j
        return ah,bh,ahp,bhp,bhpp

    def integrand(r):
        return float(np.dot(source(r,p),hair(r)))

    bulk, error = quad(integrand,p+eps,cutoff,points=[p+start,match],
                     epsabs=3e-10,epsrel=3e-10,limit=180)
    # Integrate the smooth horizon limit on the omitted interval. The weights
    # integrate the interpolant through x=eps,2eps,3eps over 0 <= x <= eps.
    near = [integrand(p+k*eps) for k in (1,2,3)]
    end_correction = eps*(23*near[0]-16*near[1]+5*near[2])/12
    linear_correction = eps*(3*near[0]-near[1])/2
    b1 = bulk+end_correction
    slope = b1/(2*p**5)
    missing_u = quad(lambda r:r*r*mode(r)[0],p,p+eps,epsabs=1e-15)[0]
    return {
        "p_star":p,"alpha_hat_star":.5/p**2,"dk2_ddelta":slope,
        "d_lambda_over_rh5_ddelta":2*slope/3,"db_over_a_ddelta_internal":b1,
        "dM_over_rh_ddelta_estimate":float((metric.sol(p+eps)[0]-missing_u)/(2*p)),
        "horizon_correction_to_slope":end_correction/(2*p**5),
        "horizon_correction_sensitivity":abs(end_correction-linear_correction)/(2*p**5),
        "quadrature_error_k2_slope":error/(2*p**5),
        "horizon_integrand":integrand(p+eps),"outer_integrand":integrand(cutoff),
        "settings":dict(far=far,cutoff=cutoff,match=match,start=start,order=order,eps=eps,rtol=rtol),
        **checks,
    }


def linear_check(out):
    path = out/"first_order.json"
    if path.exists():
        return json.loads(path.read_text())
    print("Computing the Lichnerowicz mode and the first-order response on Schwarzschild.",flush=True)
    source = make_source(out/"linear_operator")
    base = dict(far=62.,cutoff=44.,match=3.5,start=.025,order=14,eps=.00002,rtol=2e-12)
    settings = {
        "reference":base,
        "outer_radius":dict(base,far=70.,cutoff=52.),
        "horizon_offset":dict(base,eps=.000005,start=.018,order=16),
        "matching_and_tolerance":dict(base,match=4.2,rtol=2.5e-13),
        "joint_refinement":dict(base,far=70.,cutoff=52.,match=4.2,eps=.000005,
                                start=.018,order=16,rtol=2.5e-13),
    }
    trials = {}
    for name, options in settings.items():
        trials[name] = linear_run(source, **options)
        print(f"  {name}: p*={trials[name]['p_star']:.12g}, "
              f"dk2/delta={trials[name]['dk2_ddelta']:.10g}",flush=True)
    result = dict(trials["joint_refinement"], trials=trials)
    for field in ("p_star","dk2_ddelta"):
        shifts = [abs(result[field]-trial[field]) for trial in trials.values()]
        result[field+"_empirical_uncertainty"] = max(shifts)
    result["dk2_ddelta_empirical_uncertainty"] += max(
        trial["quadrature_error_k2_slope"]+trial["horizon_correction_sensitivity"]
        for trial in trials.values()
    )
    result["linear_slope_resolved"] = abs(result["dk2_ddelta"]) > result["dk2_ddelta_empirical_uncertainty"]
    numerics.atomic_json(path,result)
    return result


def archived_seeds(scan_results):
    """Read completed scan shots for continuation guesses only."""
    seeds = []
    for path in scan_results.glob("run_*/points/*/background_checkpoint.json"):
        if not path.with_name("result.json").is_file():
            continue
        try:
            state = json.loads(path.read_text())
            p, delta, radius = (float(state[key]) for key in ("p","delta","outer"))
        except (OSError,ValueError,KeyError,TypeError):
            continue
        if .876<p<=1.14 and delta>0 and radius>=6:
            seeds.append((p,state,path))
    return seeds


def seed_worker(work,p,seeds):
    checkpoint = work/"background_checkpoint.json"
    if checkpoint.exists() or not seeds:
        return
    near,state,path = min(seeds,key=lambda item:abs(p-item[0]))
    # solve_background returns to its short shooting radius and then refines
    # the new target. Avoid the same-p cache path across numerical profiles.
    if abs(p-near) >= abs(p-1) or abs(p-near)<1e-12:
        return
    numerics.atomic_json(checkpoint,state)
    numerics.atomic_json(work/"seed_provenance.json",dict(source=str(path),p=near))



def point_worker(request_path):
    """Run the installed nonlinear backend and audit the saved matching matrices."""
    import mpmath as mp

    request = json.loads(request_path.read_text())
    work = request_path.parent
    result_path = work/"result.json"
    if result_path.exists():
        result = json.loads(result_path.read_text())
    else:
        result = numerics.solve_point(request)
    mp.mp.dps = request["numerics"]["digits"]
    diagnostics = []
    for path in sorted((work/"results").glob("matched_R*.json")):
        data = json.loads(path.read_text())
        h = mp.matrix(data["horizon_data"]["endpoint"])
        o = mp.matrix(data["outer_data"]["matching_basis"])
        matrix = mp.matrix([[h[i,j] for j in range(3)]+[-o[i,j] for j in range(1,4)]
                            for i in range(6)])
        for j in range(6):
            matrix[:,j] = matrix[:,j]/mp.norm(matrix[:,j])
        singular = list(mp.svd(matrix,compute_uv=False))
        diagnostics.append(dict(
            outer_radius_internal=data["outer_radius"],
            matching_radius_internal=data["matching_radius"],
            matching_residual=data["matching_residual"],
            normalized_singular_values=[mp.nstr(x,25) for x in singular],
            sigma_min_over_max=mp.nstr(singular[-1]/singular[0],25),
        ))
    expected = {mp.mpf(radius) for radius in result["cutoff_radii_internal"]}
    actual = {mp.mpf(row["outer_radius_internal"]) for row in diagnostics}
    if actual != expected:
        raise RuntimeError(f"Matching matrices do not match the requested endpoint pair: {actual}, {expected}")
    numerics.atomic_json(work/"bifurcation_result.json",dict(result,matching_svd=diagnostics))


def run_workers(jobs, workers):
    from tqdm import tqdm

    tasks = [job for job in jobs if not (job/"bifurcation_result.json").is_file()]
    env = dict(os.environ, PYTHONUNBUFFERED="1")
    for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
        env[key] = "1"
    children = {}
    guard = threading.Lock()
    stop = threading.Event()

    def run(work):
        with (work/"worker.log").open("a",buffering=1) as log:
            with guard:
                if stop.is_set():
                    return 130
                process = subprocess.Popen(
                    [sys.executable,str(Path(__file__).resolve()),"--_worker",str(work/"request.json")],
                    cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT,
                )
                children[work] = process
            try:
                return process.wait()
            finally:
                with guard:
                    children.pop(work,None)

    pool = ThreadPoolExecutor(max_workers=workers)
    futures = {work:pool.submit(run,work) for work in tasks}
    completed = set()
    try:
        with tqdm(total=len(jobs)*100,initial=(len(jobs)-len(tasks))*100,
                  desc="Nonlinear bifurcation scan",unit=" work-%",dynamic_ncols=True) as bar:
            while len(completed) < len(tasks):
                active = []
                total = (len(jobs)-len(tasks))*100
                for work,future in futures.items():
                    if future.done():
                        total += 100
                        if work not in completed:
                            code = future.result()
                            completed.add(work)
                            label = str(work.relative_to(work.parents[1]))
                            tqdm.write(f"{label}: {'done' if code == 0 else 'failed; see '+str(work/'worker.log')}")
                        continue
                    progress = work/"progress.json"
                    if progress.is_file():
                        state = json.loads(progress.read_text())
                        total += 100*state["fraction"]
                        active.append(f"{work.parent.name}/{work.name}: {state['phase']}")
                bar.n = int(total)
                bar.set_postfix_str(" | ".join(active[:2]),refresh=False)
                bar.refresh()
                if len(completed) < len(tasks):
                    time.sleep(.6)
    finally:
        if len(completed) < len(tasks):
            stop.set()
            with guard:
                for process in children.values():
                    process.terminate()
        pool.shutdown(wait=True,cancel_futures=True)


def atomic_csv(path, rows):
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    tmp = path.with_suffix(".csv.tmp")
    with tmp.open("w",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def collate(out, points, linear, plot):
    import numpy as np

    p_star = linear["p_star"]
    slope = linear["dk2_ddelta"]
    u_slope = linear["dk2_ddelta_empirical_uncertainty"]
    alpha_star = linear["alpha_hat_star"]
    rows = [dict(branch="Schwarzschild",p=p_star,alpha_hat=alpha_star,alpha_hat_star_minus_alpha_hat=0.,
                 p_minus_p_star=0.,delta=0.,mass_over_rh=.5,k2_horizon=0.,lambda_over_rh5=0.)]
    fits = []
    for point in points:
        p = point["p"]
        alpha = .5/p**2
        row = dict(branch="non-Schwarzschild",p=p,alpha_hat=alpha,
                   alpha_hat_star_minus_alpha_hat=alpha_star-alpha,p_minus_p_star=p-p_star)
        rows.append(row)
        paths = point["jobs"]
        paired = {}
        for level,work in paths.items():
            path = work/"bifurcation_result.json"
            if path.exists():
                paired[level] = json.loads(path.read_text())
            else:
                row[level+"_log"] = str(work/"worker.log")
        if len(paired) < len(paths):
            row["status"] = "pending_or_failed"
        elif "refined" not in paired:
            row["status"] = "standard_only"
        else:
            row["status"] = "paired"

        for level,result in paired.items():
            for key in ("k2_horizon","delta","status","boundary_sensitivity_k2",
                        "matching_radius_sensitivity_k2","maximum_original_equation_residual"):
                row[f"{level}_{key}"] = result[key]
            row[f"{level}_sigma_min_over_max"] = min(
                float(s["sigma_min_over_max"]) for s in result["matching_svd"]
            )

        if not paired:
            continue
        result = paired.get("refined") or paired["standard"]
        other = paired.get("standard") or result
        k2,delta = float(result["k2_horizon"]),float(result["delta"])
        delta_other = float(other["delta"])
        shift = abs(k2-float(other["k2_horizon"]))
        u_k2 = shift+max(float(t["boundary_sensitivity_k2"])+float(t["matching_radius_sensitivity_k2"])
                         for t in paired.values())
        u_delta = abs(delta-delta_other)
        row.update(delta=delta,mass_over_rh=float(result["mass_over_rh"]),
                   k2_horizon=k2,lambda_over_rh5=float(result["lambda_over_rh5"]),
                   k2_empirical_uncertainty=u_k2,delta_refinement_shift=u_delta,
                   k2_resolved=abs(k2)>u_k2,k2_over_delta=k2/delta,k2_over_delta2=k2/delta**2,
                   first_order_k2=slope*delta,first_order_uncertainty=u_slope*delta+abs(slope)*u_delta,
                   k2_minus_first_order=k2-slope*delta)
        if delta > u_delta:
            row["k2_over_delta_empirical_uncertainty"] = (u_k2+abs(k2/delta)*u_delta)/(delta-u_delta)
        if row["status"] == "paired" and delta > u_delta:
            fits.append(row)

    atomic_csv(out/"bifurcation_points.csv",rows)
    windows = []
    fits.sort(key=lambda row:row["delta"])
    for count in range(3,len(fits)+1):
        window = fits[:count]
        delta = np.asarray([row["delta"] for row in window])
        dp = np.asarray([row["p_minus_p_star"] for row in window])
        ratio = np.asarray([row["k2_over_delta"] for row in window])
        errors = np.asarray([row["k2_over_delta_empirical_uncertainty"] for row in window])
        # Intercept of k2/delta = c1+c2*delta. The propagated error is an
        # envelope on the fit intercept; the window shift tests truncation.
        design = np.column_stack((np.ones(count),delta))
        inverse = np.linalg.pinv(design)
        c1,c2 = inverse @ ratio
        c1_error = float(abs(inverse[0]) @ errors)
        c1_cubic = float(np.polynomial.polynomial.polyfit(delta,ratio,2)[0])
        c1_window = abs(c1_cubic-c1)
        delta_over_dp = delta/dp
        dp_slope = float(np.polynomial.polynomial.polyfit(dp,delta_over_dp,1)[0])
        resolved = [row for row in window if row["k2_resolved"]]
        exponent = None
        if len(resolved) >= 3 and len({math.copysign(1,row["k2_horizon"]) for row in resolved})==1:
            exponent = float(np.polynomial.polynomial.polyfit(
                [math.log(row["delta"]) for row in resolved],
                [math.log(abs(row["k2_horizon"])) for row in resolved],1)[1])
        windows.append(dict(
            points=count,p_min=window[0]["p"],p_max=window[-1]["p"],delta_max=float(delta[-1]),
            dk2_ddelta_from_nonlinear=float(c1),quadratic_coefficient=float(c2),resolved_loglog_exponent=exponent,
            nonlinear_empirical_slope_uncertainty=c1_error,
            nonlinear_slope_shift_adding_cubic=float(c1_window),
            first_order_slope=slope,first_order_slope_uncertainty=u_slope,
            slope_difference=float(c1-slope),
            consistent_with_first_order=bool(abs(c1-slope)<=u_slope+c1_error+c1_window),
            ddelta_dp_extrapolated=dp_slope,
            dk2_dp_first_order=slope*dp_slope,
            dk2_dalpha_hat_first_order=-p_star**3*slope*dp_slope,
        ))
    atomic_csv(out/"bifurcation_fits.csv",windows)
    if plot:
        plot_rows(out,rows,linear)


def plot_rows(out,rows,linear):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    hairy = sorted((row for row in rows if row["branch"]=="non-Schwarzschild"
                    and "k2_horizon" in row),key=lambda row:row["delta"])
    if not hairy:
        return
    fig,axes = plt.subplots(1,2,figsize=(9,3.7),layout="constrained")
    for ax,x,y,u in zip(
        axes,("alpha_hat","delta"),("k2_horizon","k2_over_delta"),
        ("k2_empirical_uncertainty","k2_over_delta_empirical_uncertainty"),
    ):
        for status,marker in (("paired","o"),("standard_only","s"),("pending_or_failed","x")):
            subset = [row for row in hairy if row["status"]==status and u in row]
            if subset:
                ax.errorbar([row[x] for row in subset],[row[y] for row in subset],
                            yerr=[row[u] for row in subset],fmt=marker,capsize=3,
                            label=status.replace("_"," "))
        ax.ticklabel_format(axis="y",style="sci",scilimits=(-3,3))
    axes[0].plot(linear["alpha_hat_star"],0.,marker="D",markersize=5,
                 color="black",label="Schwarzschild merger")
    axes[0].set(xlabel=r"$\hat{\alpha}$",ylabel=r"$k_2^{(r_h)}$")
    axes[0].legend(frameon=False,fontsize=8)
    slope = linear["dk2_ddelta"]
    uncertainty = linear["dk2_ddelta_empirical_uncertainty"]
    axes[1].axhline(slope,color="black",linestyle="--",label="First-order prediction")
    axes[1].axhspan(slope-uncertainty,slope+uncertainty,color="gray",alpha=.25)
    axes[1].set(xlabel=r"$\delta$",ylabel=r"$k_2^{(r_h)}/\delta$")
    axes[1].legend(frameon=False,fontsize=8)
    fig.savefig(out/"bifurcation.png",dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--linear-only",action="store_true",help="Run just the independent Schwarzschild calculation.")
    parser.add_argument("--pilot",action="store_true",help="Run both settings at the two widest default offsets.")
    grid = parser.add_mutually_exclusive_group()
    grid.add_argument("--p",nargs="+",type=float,help="Explicit internal horizon radii on the hairy side.")
    grid.add_argument("--alpha-hat",nargs="+",type=float,help="Explicit alpha/r_h^2 values on the hairy side.")
    grid.add_argument("--offsets",nargs="+",type=float,help="Positive offsets p-p_star.")
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--standard-only",action="store_true",help="Skip joint nonlinear refinement.")
    parser.add_argument("--config",type=Path,default=ROOT/"scan_config.json")
    parser.add_argument("--output",type=Path,default=ROOT/"results"/"bifurcation")
    parser.add_argument("--no-plot",action="store_true")
    parser.add_argument("--_worker",type=Path,help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args._worker:
        point_worker(args._worker)
        return 0
    if args.workers<1:
        parser.error("--workers must be positive")
    if args.pilot and any(values is not None for values in (args.p,args.alpha_hat,args.offsets)):
        parser.error("--pilot selects its own grid")
    try:
        import scipy
        import mpmath
        import numpy
        import sympy
        if not args.linear_only:
            import tqdm
            if not args.no_plot:
                import matplotlib
    except ImportError as exc:
        parser.error(f"{exc}. Install the scan dependencies and run python -m pip install scipy.")
    config = json.loads(args.config.read_text())
    standard = config["numerics"].copy()
    refined = dict(standard,
                   digits=max(110,standard["digits"]+15),
                   outer=float(standard["outer"])+6,
                   cutoff=float(standard["outer"])+2,
                   epsilon_background=str(float(standard["epsilon_background"])/2),
                   epsilon_tide=str(float(standard["epsilon_tide"])/2),
                   horizon_order=standard["horizon_order"]+2,
                   asymptotic_order=standard["asymptotic_order"]+4,
                   integration_order=standard["integration_order"]+2,
                   fraction=str(float(standard["fraction"])*.75))
    profiles = {"standard":standard}
    if not args.standard_only:
        profiles["refined"] = refined
    if not args.linear_only:
        for settings in profiles.values():
            validate_config(dict(config,numerics=settings,selected_branch_p_min=.877,selected_branch_p_max=1.0))
    manifest = dict(
        backend_hash=backend_hash(),
        script_hash=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        versions=dict(python=sys.version,scipy=scipy.__version__,mpmath=mpmath.__version__,
                      numpy=numpy.__version__,sympy=sympy.__version__),
        profiles=profiles,
        hair_amplitude="delta = p*B_prime(p)-1",
    )
    digest = hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest()[:16]
    out = args.output.resolve()/("run_"+digest)
    out.mkdir(parents=True,exist_ok=True)
    with acquire_run_lock(out/".bifurcation.lock"):
        print("Output directory:",out,flush=True)
        numerics.atomic_json(out/"settings.json",manifest)
        linear = linear_check(out)
        print(f"p*={linear['p_star']:.12g}, alpha_hat*={linear['alpha_hat_star']:.12g}, "
              f"dk2/delta={linear['dk2_ddelta']:.5g} "
              f"+/- {linear['dk2_ddelta_empirical_uncertainty']:.2g} (empirical)",flush=True)
        if args.linear_only:
            return 0
        if args.alpha_hat and any(not math.isfinite(a) or a<=0 for a in args.alpha_hat):
            parser.error("--alpha-hat values must be positive and finite")
        p_star = linear["p_star"]
        offsets = args.offsets or (DEFAULT_OFFSETS[:2] if args.pilot else DEFAULT_OFFSETS)
        if args.p:
            grid = args.p
        elif args.alpha_hat:
            grid = [math.sqrt(.5/a) for a in args.alpha_hat]
        else:
            grid = [p_star+dp for dp in offsets]
        if any(not math.isfinite(p) or not p_star+1e-4<=p<=.92 for p in grid):
            parser.error(f"Choose hairy-side points with p* + 0.0001 <= p <= .92, p*={p_star:.12g}")
        from decimal import Decimal, localcontext
        points,jobs = [],[]
        seeds = archived_seeds(ROOT/"results")
        for p in sorted(set(grid),reverse=True):
            tag = "p_"+format(p,".17g").replace(".","p")
            point = dict(p=p,jobs={})
            points.append(point)
            # Preserve the requested p with enough decimal digits for numerical restart.
            with localcontext() as context:
                context.prec = 120
                alpha = str(Decimal(".5")/Decimal(str(p))**2)
            for level,settings in profiles.items():
                work = out/"points"/tag/level
                work.mkdir(parents=True,exist_ok=True)
                numerics.atomic_json(work/"request.json",dict(
                    alpha=alpha,p=str(p),workdir=str(work),numerics=settings,
                    configuration_hash=digest))
                seed_worker(work,p,seeds)
                point["jobs"][level] = work
                jobs.append(work)
        try:
            run_workers(jobs,args.workers)
        finally:
            collate(out,points,linear,plot=not args.no_plot)
        failed = [job for job in jobs if not (job/"bifurcation_result.json").exists()]
        if failed:
            print(f"{len(failed)} cases incomplete. Rerun the same command to reuse completed cases.",flush=True)
        return int(bool(failed))


if __name__=="__main__":
    raise SystemExit(main())
