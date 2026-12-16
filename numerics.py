"""Generalize the archived KI calculation by solving new backgrounds in rho=m2*r.

The internal equations have m2=1 and horizon rho_h=p. The requested physical
family has fixed r_h and alpha/r_h**2=1/(2*p**2). A different p is a NEW background,
not a rescaling of the baseline background.
"""
from __future__ import annotations
from decimal import Decimal as D, getcontext
from pathlib import Path
import csv
import json
import os
import shutil
import sys
import time

ROOT=Path(__file__).resolve().parent
SEED="0.36330187862793009670821119521759888917363542681123620818280492682885820301771527"
BACKGROUND_TAYLOR_ORDER = 30
BACKGROUND_HORIZON_ORDER = 22
SHOOTING_RESIDUAL_TOLERANCE = "1e-35"
FINAL_BACKGROUND_RESIDUAL_LIMIT = "1e-30"
MATCHING_RESIDUAL_LIMIT = "1e-45"

def atomic_json(path,data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_suffix(path.suffix+".tmp")
    temp.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    temp.replace(path)

class Progress:
    def __init__(self,path):
        self.path=Path(path);self.started=time.time();self.phase="starting";self.base=0;self.width=0
    def set(self,phase,fraction,**extra):
        self.phase=phase
        atomic_json(self.path,dict(phase=phase,fraction=max(0,min(1,float(fraction))),
                    elapsed_seconds=time.time()-self.started,updated=time.time(),**extra))
    def integration(self,r,start,end):
        fraction=float((r-start)/(end-start)) if end!=start else 1.
        self.set(self.phase,self.base+self.width*fraction,r=str(r),start=str(start),end=str(end))

def import_operators(workdir):
    os.environ["TLN_WORKDIR"]=str(workdir)
    sys.path.insert(0,str(ROOT/"vendor/step6_9"))
    import setup_operators as op
    cached=ROOT/"vendor/step6_9/results/schwarzschild_asymptotic_operators.pkl"
    shutil.copy2(cached,workdir/"results/schwarzschild_asymptotic_operators.pkl")
    return op

def root_near(bg,p,R,seed,*,order,horder,width="0.00001",tol=SHOOTING_RESIDUAL_TOLERANCE,maxiter=24):
    """Deflated local secant search; delta=0 is never an accepted hairy root."""
    bg.RH=D(str(p));R=D(str(R));seed=D(str(seed));tol=D(tol)
    floor=D("1e-9")
    def evaluate(x):
        if x<=floor or x>D(5):
            raise RuntimeError("Shot left the selected positive-delta branch.")
        residual,y,_,_,_=bg.integrate(x,R,order=order,horder=horder)
        return residual/x,residual,y
    x0=seed
    f0,res0,y0=evaluate(x0)
    if abs(res0)<tol:return x0,res0,y0
    width=D(width)
    for factor in [D(1),D("-1"),D(".1"),D("-.1"),D(".01")]:
        try:
            x1=x0+factor*width;f1,res1,y1=evaluate(x1);break
        except (RuntimeError,ArithmeticError):continue
    else:raise RuntimeError("No valid neighboring shot; reduce continuation step.")
    for iteration in range(maxiter):
        print(f"background p={p} R={R} iteration={iteration} delta={x1} residual={res1}",flush=True)
        if abs(res1)<tol:return x1,res1,y1
        if f1==f0:raise RuntimeError("Degenerate deflated shooting derivative.")
        step=-f1*(x1-x0)/(f1-f0)
        cap=max(D(".002"),abs(x1)*D(".4"))
        step=max(-cap,min(cap,step))
        for _ in range(18):
            x2=x1+step
            try:
                f2,res2,y2=evaluate(x2)
                break
            except (RuntimeError,ArithmeticError):step/=2
        else:raise RuntimeError("Local shooting step failed; no branch value accepted.")
        if x2==x1:raise RuntimeError("Shooting stagnated before residual tolerance.")
        x0,f0=x1,f1;x1,f1,res1,y1=x2,f2,res2,y2
    raise RuntimeError("Deflated shooting failed to converge.")

def solve_background(op,p,outer,config,workdir,progress,seed=None):
    bg=op.q.bg;digits=config["digits"];getcontext().prec=digits+10
    target=D(str(p));outer=D(str(outer))
    eps=D(config["epsilon_background"])*target
    # The original background integrator receives an absolute startup offset.
    original_integrate=bg.integrate
    def integrate(delta,R,order=30,eps=eps,horder=22,store=False):
        return original_integrate(delta,R,order=order,eps=eps,horder=horder,store=store)
    bg.integrate=integrate
    cached=workdir/"background_checkpoint.json"
    if cached.exists():
        state=json.loads(cached.read_text())
        current=D(state["p"]);delta=D(state["delta"]);lastR=D(state["outer"])
        slope=D(state.get("slope","3.13"))
    elif seed is not None:
        current=target
        lastR=D(seed["radius"])
        slope=D("3.13")
        width=str((-2*lastR).exp()*D(".01"))
        delta,_,_=root_near(bg,current,lastR,seed["delta"],order=BACKGROUND_TAYLOR_ORDER,
                            horder=BACKGROUND_HORIZON_ORDER,width=width)
        atomic_json(cached,dict(p=str(current),delta=str(delta),outer=str(lastR)))
    else:
        current=D(1);delta=D(SEED);lastR=D(6)
        # Initial tangent estimate near p=1; it is a shooting guess, not a
        # prescribed background. Recomputed from accepted continuation steps.
        slope=D("3.13")
        bg.RH=current
        delta,_,_=root_near(bg,current,lastR,delta,order=BACKGROUND_TAYLOR_ORDER,
                            horder=BACKGROUND_HORIZON_ORDER,width="1e-7")
        atomic_json(cached,dict(p=str(current),delta=str(delta),outer=str(lastR)))
    # Local continuation at a short endpoint keeps nearby shots well behaved.
    if current!=target:
        if lastR!=D(6):
            delta,_,_=root_near(bg,current,D(6),delta,order=BACKGROUND_TAYLOR_ORDER,
                                horder=BACKGROUND_HORIZON_ORDER,width="1e-7")
        lastR=D(6);step=D(config["continuation_step"])
        while current!=target:
            candidate=current+max(-step,min(step,target-current))
            try:
                prediction=delta+slope*(candidate-current)
                next_delta,_,_=root_near(bg,candidate,D(6),prediction,order=BACKGROUND_TAYLOR_ORDER,
                                         horder=BACKGROUND_HORIZON_ORDER,width="1e-5")
            except (RuntimeError,ArithmeticError):
                step/=2
                if step<D("0.00002"):raise
                continue
            slope=(next_delta-delta)/(candidate-current)
            delta=next_delta;current=candidate
            atomic_json(cached,dict(p=str(current),delta=str(delta),outer="6",slope=str(slope)))
            progress.set("background continuation",.04+.07*float(abs((current-1)/(target-1))),p=str(current))
    # Keep the original shooting ladder through R=40. Beyond it, continue
    # in small increments to keep the growing Yukawa mode under control.
    extension = (D(r) for r in range(40, int(outer), 4))
    radii=sorted({D(10),D(14),D(20),D(28),D(36),outer,*extension})
    radii=[r for r in radii if lastR<r<=outer]
    for i,R in enumerate(radii):
        # Deliberately small secant offsets at long endpoints avoid exciting a large growing mode.
        width=str(max(D("1e-55"),(-2*lastR).exp()*D(".01")))
        delta,_,_=root_near(bg,target,R,delta,order=BACKGROUND_TAYLOR_ORDER,
                            horder=BACKGROUND_HORIZON_ORDER,width=width)
        lastR=R
        atomic_json(cached,dict(p=str(target),delta=str(delta),outer=str(R),slope=str(slope)))
        progress.set("background outer refinement",.12+.13*(i+1)/max(1,len(radii)),outer=str(R))
    bg.RH=target
    residual,y,records,steps,seconds=bg.integrate(
        delta,outer,order=BACKGROUND_TAYLOR_ORDER,horder=BACKGROUND_HORIZON_ORDER,store=True)
    if abs(residual)>D(FINAL_BACKGROUND_RESIDUAL_LIMIT):raise RuntimeError("Final background boundary residual failed.")
    mass=outer*(1-y[1])/2
    if mass<=0:raise RuntimeError("Nonpositive ADM-mass estimator; outside selected physical segment.")
    if delta<D("1e-8"):raise RuntimeError("Collapsed onto Schwarzschild instead of a resolved hairy branch.")
    normalization=y[0]/y[1]
    names=["r","A_normalized","B","A_raw","Ricci_t_t","d_Ricci_t_t_dr","Ricci_r_r",
           "Ricci_squared","Kretschmann","Ricci_scalar","metric_equation_relative_residual",
           "radial_field_equation_residual"]
    rows=[];maximum=D(0)
    with (workdir/"background.csv").open("w",newline="") as stream:
        writer=csv.writer(stream);writer.writerow(names)
        for r,row in records:
            A,B,U,Z,V=row;g=bg.diagnostics(r,row)
            maximum=max(maximum,abs(g["metric_equation_relative_residual"]),abs(g["radial_field_equation_residual"]))
            values=[r,A/normalization,B,A,U,Z,V,g["Ricci_squared"],g["Kretschmann"],g["R"],
                    g["metric_equation_relative_residual"],g["radial_field_equation_residual"]]
            writer.writerow([str(v) for v in values]);rows.append(dict(zip(names,map(str,values))))
    metadata=dict(delta=str(delta),outer_radius=str(outer),finite_radius_mass=str(mass),
                  A_infinity_estimate=str(normalization),horizon_radius=str(target),mu=1,
                  working_digits=digits,boundary_residual=str(residual),maximum_background_residual=str(maximum),
                  steps=steps,integration_seconds=seconds,source="fresh nonlinear horizon shooting")
    if maximum>D("1e-24"):raise RuntimeError("Independent background equation checks failed.")
    atomic_json(workdir/"background_metadata.json",metadata)
    return rows,metadata

def solve_point(request):
    workdir=Path(request["workdir"]);workdir.mkdir(parents=True,exist_ok=True)
    progress=Progress(workdir/"progress.json");config=request["numerics"]
    progress.set("loading exact KI operators",.01)
    op=import_operators(workdir);q=op.q;mp=q.mp
    mp.mp.dps=config["digits"];getcontext().prec=config["digits"]+10
    p=mp.sqrt(mp.mpf(".5")/mp.mpf(request["alpha"]))
    scale=max(mp.mpf(1),p)
    outer=mp.mpf(config["outer"])*scale
    cutoff=mp.mpf(config["cutoff"])*scale
    match=mp.mpf(6)*p;eps=mp.mpf(config["epsilon_tide"])*p
    tidal_radii = (
        [mp.mpf(radius) for radius in request["tidal_outer_radii"]]
        if "tidal_outer_radii" in request else [cutoff, outer]
    )
    if len(tidal_radii)<2 or not all(
        left<right for left,right in zip([match,*tidal_radii],tidal_radii)
    ) or tidal_radii[-1]>outer:
        raise ValueError("Tidal radii must increase from above the matching radius to at most the background endpoint.")
    rows,metadata=solve_background(op,p,outer,config,workdir,progress,seed=request.get("background_seed"))
    q.metadata=metadata;q.records=rows
    # Retain the archived auxiliary KI reference weights. The asymptotic source/
    # response basis uses this point's new mass separately; physical b/a does
    # not depend on the optional three-master chart's reference mass.
    mp.mp.dps=config["digits"]
    import endpoints as ep
    progress.set("horizon Frobenius basis",.26)
    horpath=workdir/"results/horizon_basis.json"
    horizon=json.loads(horpath.read_text()) if horpath.exists() else ep.build_horizon(order=config["horizon_order"])
    progress.set("massive and massless endpoint bases",.31)
    asympath=workdir/"results/asymptotic_basis.json"
    asym=json.loads(asympath.read_text()) if asympath.exists() else ep.build_asym(
        order=config["asymptotic_order"]+4,mass=metadata["finite_radius_mass"])
    import solve_matching as sol
    sol.HORIZON=horizon;sol.ASY=asym;sol.ANORM=mp.mpf(metadata["A_infinity_estimate"])
    sol.lc.RADII=[mp.mpf(z["r"]) for z in rows];sol.lc.series.cache_clear()
    # Hook updates a small atomic progress file rather than printing from six workers into one console.
    if hasattr(sol,"PROGRESS_HOOK"):sol.PROGRESS_HOOK=progress.integration
    progress.phase="horizon basis integration";progress.base=.35;progress.width=.18
    progress.set(progress.phase,.35)
    H,hd=sol.get_horizon(str(match),str(eps),config["integration_order"],config["fraction"])
    results=[]
    for i,R in enumerate(tidal_radii):
        progress.phase=f"tidal matching {i+1}/{len(tidal_radii)}"
        progress.base=.54+i*.30/len(tidal_radii);progress.width=.28/len(tidal_radii)
        progress.set(progress.phase,progress.base)
        data=sol.match_problem(outer=str(R),match=str(match),eps=str(eps),
              integration_order=config["integration_order"],asym_order=config["asymptotic_order"],
              fraction=config["fraction"])
        if mp.mpf(data["matching_residual"])>mp.mpf(MATCHING_RESIDUAL_LIMIT):
            raise RuntimeError("Two-sided matching residual failed.")
        b=mp.mpf(data["outer_coefficients"][1][0])
        results.append((data,b/(2*p**5)))
        atomic_json(workdir/f"cutoff_{i+1}.json",dict(
            radius=str(R), k2=str(results[-1][1]), lambda_over_rh5=str(b/(3*p**5)),
            response_b_over_a_rh5=str(b/p**5), matching_residual=data["matching_residual"],
            **data["homogeneous_matching_svd"],
        ))
    final,k2=results[-1];b=mp.mpf(final["outer_coefficients"][1][0])
    progress.set("independent equations and matching-radius check",.86)
    import verify_and_reconstruct as vr
    selected=[]
    for target in [p*mp.mpf("1.1"),p*3,match,match+p*2]:
        rec=min(final["physical_records"],key=lambda z:abs(mp.mpf(z["r"])-target))
        if rec["r"] not in [v["r"] for v in selected]:selected.append(rec)
    verification=[]
    for i,rec in enumerate(selected):
        verification.append(vr.reconstruct_at(mp.mpf(rec["r"]),mp.matrix(rec["state"])))
        progress.set("independent original-equation checks",.87+.06*(i+1)/len(selected))
    residual=max(mp.mpf(z["original_equation_checks"]["maximum_normalized"]) for z in verification)
    if residual>mp.mpf("1e-24"):raise RuntimeError("Original projected/metric equation residual failed.")
    # Independently shift the matching point while retaining the same endpoint basis.
    H=mp.matrix(final["horizon_data"]["endpoint"]);match2=match+2*p
    progress.phase="matching-radius sensitivity";progress.base=.94;progress.width=.05
    H2,_,_=sol.integrate(match,match2,H,order=config["integration_order"],fraction=config["fraction"])
    O=mp.matrix(final["outer_data"]["matching_basis"])
    O2,_,_=sol.integrate(match,match2,O,order=config["integration_order"],fraction=config["fraction"])
    mat=mp.matrix([[H2[i,j] for j in range(3)]+[-O2[i,j] for j in range(1,4)] for i in range(6)])
    connection=mp.lu_solve(mat,O2[:,0])
    shifted=connection[3]/(2*p**5)
    match_sensitivity=abs(shifted-k2)
    cutoff_sensitivity=abs(k2-results[-2][1])
    mass=mp.mpf(metadata["finite_radius_mass"])
    lam=b/3
    status="converged_empirical" if cutoff_sensitivity<=mp.mpf(config["absolute_tolerance"])+abs(k2)*mp.mpf(config["relative_tolerance"]) else "needs_boundary_refinement"
    if match_sensitivity>mp.mpf("1e-15")*(1+abs(k2)):status="needs_integration_refinement"
    result=dict(alpha_over_rh2=request["alpha"],p=str(p),branch="Lu_original_positive_mass_segment",
        status=status,source="new_nonlinear_background_and_KI_tidal_matching",
        k2_horizon=str(k2),lambda_over_rh5=str(lam/p**5),Lambda_E=str(lam/mass**5),
        mass_over_rh=str(mass/p),delta=metadata["delta"],response_b_internal=str(b),
        boundary_sensitivity_k2=str(cutoff_sensitivity),matching_radius_sensitivity_k2=str(match_sensitivity),
        maximum_original_equation_residual=str(residual),cutoff_radii_internal=[str(r) for r in tidal_radii],
        matching_residual=final["matching_residual"],homogeneous_matching_svd=final["homogeneous_matching_svd"],
        KI_reference_mass_internal=str(q.MREF),
        background=metadata,configuration_hash=request["configuration_hash"],
        interpretations=["Empirical cutoff differences are not rigorous error bounds.",
                         "No independent scattering/EFT matching or dynamical stability calculation is performed.",
                         "Internal m2=1; physical r_h is held fixed and alpha/r_h^2=1/(2*p^2)."])
    atomic_json(workdir/"verification.json",verification)
    atomic_json(workdir/"result.json",result)
    progress.set("complete",1,status=status,k2=str(k2))
    return result

def main():
    import argparse,traceback
    parser=argparse.ArgumentParser();parser.add_argument("--request",required=True)
    args=parser.parse_args();request=json.loads(Path(args.request).read_text())
    try:solve_point(request)
    except BaseException as error:
        atomic_json(Path(request["workdir"])/"failure.json",
                    dict(error=type(error).__name__,message=str(error),traceback=traceback.format_exc(),
                         configuration_hash=request["configuration_hash"]))
        traceback.print_exc();raise

if __name__=="__main__":main()
