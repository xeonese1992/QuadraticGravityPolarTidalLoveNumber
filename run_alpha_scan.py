"""Parallel, restartable fixed-horizon scan of static electric quadrupolar TLNs.

Terminal: python run_alpha_scan.py --workers 6
JupyterLab/IPython console: %run run_alpha_scan.py --pilot --workers 2
Workers are independent subprocesses using this kernel's sys.executable.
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
import subprocess
import sys
import threading
import time

ROOT=Path(__file__).resolve().parent
VERSION="1.0.0"

def acquire_run_lock(path):
    """An OS advisory lock is released automatically even after an interrupted parent."""
    stream=Path(path).open("a+")
    try:
        if os.name=="nt":
            import msvcrt
            stream.seek(0);stream.write("1");stream.flush();stream.seek(0)
            msvcrt.locking(stream.fileno(),msvcrt.LK_NBLCK,1)
        else:
            import fcntl
            fcntl.flock(stream.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
    except OSError:
        stream.close()
        raise RuntimeError("Another scan is already using this output directory. Choose --output or wait for it.")
    return stream

def atomic_json(path,data):
    path=Path(path);temp=path.with_suffix(path.suffix+".tmp")
    temp.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n");temp.replace(path)

def read_json(path,default=None):
    try:return json.loads(Path(path).read_text())
    except (OSError,ValueError):return default

def backend_hash():
    digest=hashlib.sha256()
    paths=[ROOT/"numerics.py",*sorted((ROOT/"vendor").rglob("*.py")),
           *sorted((ROOT/"vendor").rglob("*.pkl")),*sorted((ROOT/"vendor").rglob("first_order_coefficients.json"))]
    for path in paths:
        digest.update(path.relative_to(ROOT).as_posix().encode());digest.update(path.read_bytes())
    return digest.hexdigest()

def validate_config(config):
    amin=float(config["alpha_min"]);amax=float(config["alpha_max"])
    if not (math.isfinite(amin) and math.isfinite(amax) and 0<=amin<amax):
        raise ValueError("Require 0 <= alpha_min < alpha_max; negative alpha is a different asymptotic problem.")
    if int(config["alpha_grid_points"])<2 or int(config["hairy_grid_points"])<2:
        raise ValueError("Both grid counts must be >=2.")
    if int(config["workers"])<1:raise ValueError("workers must be >=1.")
    if not (.876 < float(config["selected_branch_p_min"]) < float(config["selected_branch_p_max"]) < 1.143):
        raise ValueError("This release tracks the original positive-delta, positive-mass segment strictly inside 0.876<p<1.143.")
    radius=config.get("horizon_radius_km")
    if radius is not None and (not math.isfinite(float(radius)) or float(radius)<=0):
        raise ValueError("horizon_radius_km must be positive or null.")
    mass=float(config["conditional_gw_mass_lower_eV"])
    if not math.isfinite(mass) or mass<=0:raise ValueError("conditional_gw_mass_lower_eV must be positive.")
    n=config["numerics"]
    if not (90<=int(n["digits"])<=300):raise ValueError("digits must be between 90 and 300.")
    if not (20<=float(n["cutoff"])<float(n["outer"])):raise ValueError("Require 20 <= cutoff < outer.")
    if int(n["integration_order"])<18 or int(n["horizon_order"])<12 or int(n["asymptotic_order"])<20:
        raise ValueError("Series orders below supported numerical settings.")
    for name in ["epsilon_background","epsilon_tide","continuation_step","fraction",
                 "absolute_tolerance","relative_tolerance"]:
        value=float(n[name])
        if not math.isfinite(value) or value<=0:raise ValueError(name+" must be positive.")
    if float(n["epsilon_background"])>.002 or float(n["epsilon_tide"])>.001:
        raise ValueError("Startup offsets exceed the tested horizon-series region.")
    if float(n["continuation_step"])>.01 or float(n["fraction"])>.04:
        raise ValueError("Continuation/integration step exceeds supported conservative settings.")
    # Long exponential evolution needs additional guard digits.
    maximum_internal=float(n["outer"])*max(1,float(config["selected_branch_p_max"]))
    if int(n["digits"])<max(90,math.ceil(2*maximum_internal/math.log(10))+40):
        raise ValueError("Increase working digits for this outer radius (exponential conditioning guard).")

def make_grid(config,pilot=False,alphas=None):
    lo=float(config["alpha_min"]);hi=float(config["alpha_max"])
    if alphas is not None:
        grid=sorted(set(float(x) for x in alphas))
        if any(not math.isfinite(x) or x<lo or x>hi for x in grid):
            raise ValueError("Every explicit alpha must be finite and within the configured scan range.")
        return grid
    if pilot:return sorted({0.,.49,.5,.51}&{x for x in [0.,.49,.5,.51] if lo<=x<=hi})
    n=int(config["alpha_grid_points"])
    grid=[lo+(hi-lo)*i/(n-1) for i in range(n)]
    # Sample the physical branch more densely, without erasing the requested zero-to-upper-bound grid.
    p0=float(config["selected_branch_p_min"]);p1=float(config["selected_branch_p_max"])
    for i in range(int(config["hairy_grid_points"])):
        p=p0+(p1-p0)*i/(int(config["hairy_grid_points"])-1)
        alpha=.5/p**2
        if lo<=alpha<=hi:grid.append(alpha)
    if lo<=.5<=hi:grid.append(.5)
    return sorted({round(x,14) for x in grid})

def conditional_bound(config):
    # hbar*c = 1.973269804e-10 eV km; m2^2=1/(2 alpha).
    length_km=1.973269804e-10/float(config["conditional_gw_mass_lower_eV"])
    alpha_km2=.5*length_km**2
    radius=config.get("horizon_radius_km")
    return dict(m2_lower_eV=config["conditional_gw_mass_lower_eV"],alpha_upper_km2=alpha_km2,
                sqrt_alpha_upper_km=math.sqrt(alpha_km2),
                alpha_over_rh2_upper=None if radius is None else alpha_km2/float(radius)**2,
                applied_as_cut=False,
                caveat="Conditional perturbative-EFT/no-cancellation GW estimate, not an exclusion of the nonperturbative Lu branch.",
                reference="Kim, Kobakhidze & Picker, EPJC 81, 362 (2021), Eq. (37); DOI 10.1140/epjc/s10052-021-09138-0.")

def point_name(alpha):
    return "alpha_"+format(alpha,".14g").replace(".","p").replace("-","m").replace("+","")

def analytic_row(alpha,config):
    radius=config.get("horizon_radius_km")
    return dict(alpha_over_rh2=alpha,alpha_km2="" if radius is None else alpha*float(radius)**2,
        branch="Schwarzschild",status="analytic_control",k2_horizon=0.,lambda_over_rh5=0.,
        Lambda_E=0.,mass_over_rh=.5,delta=0.,boundary_sensitivity_k2=0.,
        matching_radius_sensitivity_k2=0.,source="exact massless Einstein subsector")

FIELDS=["alpha_over_rh2","alpha_km2","p","branch","status","k2_horizon","lambda_over_rh5",
        "Lambda_E","mass_over_rh","delta","boundary_sensitivity_k2","matching_radius_sensitivity_k2",
        "maximum_original_equation_residual","source","message","directory"]

def write_summary(path,grid,config,jobs):
    by_alpha={j["alpha"]:j for j in jobs}
    rows=[]
    for alpha in grid:
        rows.append(analytic_row(alpha,config))
        base=dict(alpha_over_rh2=alpha,branch="Lu_original_positive_mass_segment")
        if alpha==0:
            base.update(status="no_hairy_branch_at_GR_point",message="alpha=0 evaluated as exact GR control; no finite-mass spin-2 solver.")
        elif alpha not in by_alpha:
            base.update(status="outside_selected_branch_segment",
                        message="Not evaluated on this selected segment; not a global nonexistence claim.")
        else:
            job=by_alpha[alpha];result=read_json(job["workdir"]/"result.json")
            failure=read_json(job["workdir"]/"failure.json")
            if result:base.update({k:v for k,v in result.items() if k in FIELDS})
            elif failure:base.update(status="failed",message=failure["message"])
            else:base.update(status="pending")
            base.update(directory=str(job["workdir"]),p=job["p"])
        radius=config.get("horizon_radius_km")
        base["alpha_km2"]="" if radius is None else alpha*float(radius)**2
        rows.append(base)
    tmp=path.with_suffix(".csv.tmp")
    with tmp.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=FIELDS,extrasaction="ignore")
        writer.writeheader();writer.writerows(rows)
    tmp.replace(path)
    return rows

def plot_rows(rows,path,config):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(11,4),constrained_layout=True)
    control=[r for r in rows if r["branch"]=="Schwarzschild"]
    axes[0].plot([float(r["alpha_over_rh2"]) for r in control],[0]*len(control),
                 color="0.4",ls="--",label="Schwarzschild (analytic)")
    good=[r for r in rows if r["branch"]!="Schwarzschild" and r.get("k2_horizon") is not None]
    for accepted,marker,color,label in [(True,"o","#146b8c","Lü: empirical convergence passed"),
                                       (False,"x","#d87819","Lü: refinement needed")]:
        selected=[r for r in good if (r["status"]=="converged_empirical")==accepted]
        if not selected:continue
        x=[float(r["alpha_over_rh2"]) for r in selected]
        axes[0].scatter(x,[float(r["k2_horizon"]) for r in selected],s=25,marker=marker,color=color,label=label)
        axes[1].scatter(x,[float(r["mass_over_rh"]) for r in selected],s=25,marker=marker,color=color)
    for ax in axes:
        ax.set_xlabel(r"$\alpha/r_h^2$");ax.grid(alpha=.2)
    axes[0].set_ylabel(r"$k_2^{(r_h)}$");axes[1].set_ylabel(r"$M/r_h$")
    axes[0].legend(fontsize=8);fig.suptitle("Static massless electric quadrupole; fixed horizon radius")
    bound=conditional_bound(config)["alpha_over_rh2_upper"]
    if bound is not None and float(config["alpha_min"])<=bound<=float(config["alpha_max"]):
        for ax in axes:ax.axvline(bound,color="#aa4455",ls=":",label="Conditional EFT comparison")
    fig.savefig(path,dpi=170);plt.close(fig)

def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config",type=Path,default=ROOT/"scan_config.json")
    parser.add_argument("--workers",type=int)
    parser.add_argument("--pilot",action="store_true",help="Only alpha=0,0.49,0.5,0.51; full numerical settings.")
    parser.add_argument("--alphas",nargs="+",type=float,help="Evaluate these explicit dimensionless alpha values.")
    parser.add_argument("--output",type=Path,default=ROOT/"results")
    parser.add_argument("--plan-only",action="store_true",help="Write the scan plan and analytic controls, without expensive workers.")
    parser.add_argument("--no-plot",action="store_true")
    args=parser.parse_args(argv)
    config=json.loads(args.config.read_text())
    if args.workers is not None:config["workers"]=args.workers
    validate_config(config)
    try:
        from tqdm import tqdm
        if not args.no_plot:import matplotlib
        import sympy,mpmath,numpy
    except ImportError as error:
        parser.error(str(error)+". Run install_dependencies.py inside quadraticTLN first.")
    grid=make_grid(config,args.pilot,args.alphas)
    if not grid:parser.error("No alpha points selected.")
    source_hash=backend_hash()
    settings_hash=hashlib.sha256(json.dumps(dict(numerics=config["numerics"],backend=source_hash),
                                           sort_keys=True).encode()).hexdigest()[:16]
    out=args.output.expanduser().resolve()/("run_"+settings_hash)
    out.mkdir(parents=True,exist_ok=True)
    with acquire_run_lock(out/".scan.lock"):
        jobs=[]
        for alpha in grid:
            if alpha==0:continue
            p=math.sqrt(.5/alpha)
            if not float(config["selected_branch_p_min"])<=p<=float(config["selected_branch_p_max"]):continue
            workdir=out/"points"/point_name(alpha);workdir.mkdir(parents=True,exist_ok=True)
            request=dict(alpha=str(alpha),p=format(p,".17g"),workdir=str(workdir),
                         numerics=config["numerics"],configuration_hash=settings_hash)
            atomic_json(workdir/"request.json",request)
            jobs.append(dict(alpha=alpha,p=request["p"],workdir=workdir))
        manifest=dict(version=VERSION,created=time.time(),python=sys.version,executable=sys.executable,
                      configuration=config,configuration_hash=settings_hash,backend_hash=source_hash,
                      alpha_grid=grid,conditional_observation_comparison=conditional_bound(config),
                      parallelism="independent subprocesses, one BLAS thread each",
                      branch_policy="original positive-delta segment; missing values outside the selected domain",
                      references=["https://arxiv.org/abs/1502.01028","https://arxiv.org/abs/1508.00010",
                                  "https://doi.org/10.1140/epjc/s10052-021-09138-0"])
        atomic_json(out/"run_manifest.json",manifest)
        summary=out/"summary.csv"
        rows=write_summary(summary,grid,config,jobs)
        print(f"Range: alpha/r_h^2={min(grid):.6g} to {max(grid):.6g}; {len(grid)} total alpha points.")
        print(f"Selected Lü-segment points: {len(jobs)}. Schwarzschild controls are analytic.")
        print("alpha=0 bypasses the singular massive-mode solver. Off-segment hairy values remain missing.")
        print("Output:",out,flush=True)
        if args.plan_only:
            if not args.no_plot:plot_rows(rows,out/"alpha_scan.png",config)
            return 0
        pending=[j for j in jobs if not (j["workdir"]/"result.json").exists()]
        # Begin near the established branch point. Later jobs can continue from
        # nearby completed backgrounds instead of repeating the whole path from p=1.
        pending.sort(key=lambda j:abs(float(j["p"])-1))
        skipped=len(jobs)-len(pending)
        print(f"Resume: {skipped} points already complete; {len(pending)} numerical jobs remaining.",flush=True)
        env=os.environ.copy()
        for key in ["OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","VECLIB_MAXIMUM_THREADS"]:
            env[key]="1"
        env["PYTHONUNBUFFERED"]="1"
        children={};guard=threading.Lock();stop=threading.Event()
        def run(job):
            if stop.is_set():return job,130
            checkpoint=job["workdir"]/"background_checkpoint.json"
            if not checkpoint.exists():
                candidates=[]
                for other in jobs:
                    result=read_json(other["workdir"]/"result.json")
                    state=read_json(other["workdir"]/"background_checkpoint.json")
                    if result and state and result.get("configuration_hash")==settings_hash:
                        candidates.append((abs(float(state["p"])-float(job["p"])),other,state))
                if candidates:
                    distance,other,state=min(candidates,key=lambda entry:entry[0])
                    if distance<abs(float(job["p"])-1):
                        atomic_json(checkpoint,state)
                        atomic_json(job["workdir"]/"seed_provenance.json",
                                    dict(source=str(other["workdir"]),seed=state,
                                         purpose="initial guess only; target background is solved again"))
            with (job["workdir"]/"worker.log").open("a",buffering=1) as log:
                child=subprocess.Popen([sys.executable,str(ROOT/"numerics.py"),"--request",
                                        str(job["workdir"]/"request.json")],
                                       stdout=log,stderr=subprocess.STDOUT,env=env,cwd=ROOT)
                with guard:children[str(job["workdir"])]=child
                code=child.wait()
                with guard:children.pop(str(job["workdir"]),None)
            return job,code
        executor=ThreadPoolExecutor(max_workers=min(int(config["workers"]),max(1,len(pending))))
        futures=[executor.submit(run,j) for j in pending]
        bar=tqdm(total=max(1,len(jobs))*100,initial=skipped*100,unit="work-%",dynamic_ncols=True,
                 desc="Quadratic TLN scan",mininterval=.4)
        try:
            processed=set()
            while futures and not all(f.done() for f in futures):
                progress=skipped*100.;active=[]
                for f,job in zip(futures,pending):
                    if f.done():
                        progress+=100
                        if f not in processed:
                            finished,code=f.result();processed.add(f)
                            result=read_json(finished["workdir"]/"result.json",{})
                            tqdm.write(f"alpha={finished['alpha']:.8g}: {result.get('status','FAILED; inspect worker.log')}")
                            rows=write_summary(summary,grid,config,jobs)
                    else:
                        status=read_json(job["workdir"]/"progress.json",{})
                        progress+=100*float(status.get("fraction",0))
                        if status:active.append(f"{job['alpha']:.4g}: {status.get('phase','starting')}")
                bar.n=progress;bar.set_postfix_str(" | ".join(active[:2]));bar.refresh()
                time.sleep(.5)
            for f in futures:f.result()
            bar.n=max(1,len(jobs))*100;bar.refresh()
        except KeyboardInterrupt:
            stop.set();print("\nStopping workers; completed checkpoints will be reused.",flush=True)
            for f in futures:f.cancel()
            with guard:
                for child in children.values():child.terminate()
            raise
        finally:
            bar.close();executor.shutdown(wait=True,cancel_futures=True)
            rows=write_summary(summary,grid,config,jobs)
            if not args.no_plot:plot_rows(rows,out/"alpha_scan.png",config)
        failed=[j for j in jobs if not (j["workdir"]/"result.json").exists()]
        print("Saved:",summary)
        if failed:
            print(f"{len(failed)} numerical points failed or were interrupted. Rerun the same command to retry.")
            return 1
        flagged=[r for r in rows if r.get("status","").startswith("needs_")]
        print(f"Numerical points complete; {len(flagged)} require additional refinement.")
        return 0

if __name__=="__main__":
    raise SystemExit(main())
