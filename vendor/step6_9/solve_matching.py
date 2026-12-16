"""High-precision two-sided matching of the static KI invariant system."""
import sys,json,time,pickle,os
from pathlib import Path
from decimal import Decimal
from functools import lru_cache
import endpoints as ep
import setup_operators as op
q=op.q;mp=q.mp;sp=q.sp;ROOT=op.ROOT
sys.path.insert(0,str(ROOT.parent/'step5'))
import local_checks as lc

LJ=sp.lambdify(op.keys,list(q.LREG),'mpmath',cse=True)
RECJ=[sp.lambdify(op.keys,list(v),'mpmath',cse=True) for v in q.RECREG]
PROGRESS_HOOK=None
HORIZON=json.loads((ROOT/'results/horizon_basis.json').read_text())
ASY=json.loads((ROOT/'results/asymptotic_basis.json').read_text())
ANORM=mp.mpf(q.metadata['A_infinity_estimate'])

def background_row(radius):
 r=mp.mpf(radius)
 if r>=mp.mpf(q.records[0]['r']):return lc.row_at(r)
 x=r-mp.mpf(str(q.bg.RH))
 aa=[mp.mpf(v)/ANORM for v in HORIZON['A_coeff']];bb=[mp.mpf(v) for v in HORIZON['B_coeff']]
 def val(cs,n=0):return sum((mp.fac(k)/mp.fac(k-n)*cs[k]*x**(k-n) for k in range(n,len(cs))),mp.mpf(0))
 a,b,ap,bp,bpp=val(aa),val(bb),val(aa,1),val(bb,1),val(bb,2)
 rt=(b-1+r*bp)/r**2;rz=bpp/r-2*(b-1)/r**3;rr=(b-1+r*b*ap/a)/r**2
 return dict(r=str(r),A_normalized=str(a),B=str(b),Ricci_t_t=str(rt),d_Ricci_t_t_dr=str(rz),Ricci_r_r=str(rr))

def L_coeffs(radius,order):
 """CSE evaluation of rational coefficients on Decimal background Taylor jets."""
 row=background_row(radius);r0=Decimal(row['r'])
 names=['A_normalized','B','Ricci_t_t','d_Ricci_t_t_dr','Ricci_r_r']
 cs=q.bg.step_series(r0,[Decimal(row[k]) for k in names],order=order+3)
 q.ORDER=order+2
 ys=[q.Jet([mp.mpf(str(v)) for v in p.c]) for p in cs]
 rr=q.Jet([mp.mpf(radius),1]);a,b=ys[:2]
 vals=LJ(rr,a,b,a.d(),b.d(),q.Jet(1),b.d().d())
 out=[]
 for k in range(order):out.append(mp.matrix([[vals[i*6+j].c[k] if isinstance(vals[i*6+j],q.Jet) else (mp.mpf(vals[i*6+j]) if k==0 else mp.mpf(0)) for j in range(6)] for i in range(6)]))
 return out

def taylor_columns(L,state,order):
 cs=[state]
 for n in range(order):
  cs.append(sum((L[k]*cs[n-k] for k in range(n+1)),mp.zeros(state.rows,state.cols))/(n+1))
 return cs

def evaluate_polynomial(cs,h):
 out=mp.zeros(cs[0].rows,cs[0].cols)
 for v in reversed(cs):out=out*h+v
 return out

def integrate(start,end,state,order=20,fraction='0.045',maxstep='0.2',targets=None,verbose=False):
 r=mp.mpf(start);end=mp.mpf(end);direction=1 if end>r else -1
 targets=[] if targets is None else sorted([mp.mpf(t) for t in targets if min(r,end)<=mp.mpf(t)<=max(r,end)],reverse=direction<0)
 targets=[t for t in targets if direction*(t-r)>mp.mpf('1e-65')]
 checkpoints=[];steps=0;beg=time.time()
 while direction*(end-r)>mp.mpf('1e-60'):
  h=direction*min(mp.mpf(maxstep),mp.mpf(fraction)*(r-mp.mpf(str(q.bg.RH))),abs(end-r))
  if targets and direction*(r+h-targets[0])>=0:h=targets[0]-r
  coeff=L_coeffs(r,order);ss=taylor_columns(coeff,state,order)
  state=evaluate_polynomial(ss,h);r+=h;steps+=1
  if PROGRESS_HOOK is not None and steps%10==0:PROGRESS_HOOK(r,mp.mpf(start),end)
  if targets and abs(r-targets[0])<mp.mpf('1e-60'):
   checkpoints.append((r,state.copy()));targets.pop(0)
  if verbose and steps%50==0:print('integrate',float(start),'to',float(end),'r',float(r),'steps',steps,'seconds',round(time.time()-beg,1),flush=True)
 return state,checkpoints,dict(steps=steps,seconds=time.time()-beg,order=order,fraction=str(fraction),maxstep=str(maxstep))

def matstrings(a,n=50):return [[mp.nstr(v,n) for v in row] for row in a.tolist()]

def homogeneous_matching_svd(matrix):
 """Diagnose the source-free matching matrix in the existing KI state coordinates."""
 norms = [mp.norm(matrix[:, j], 2) for j in range(matrix.cols)]
 if any(not norm for norm in norms):
  raise RuntimeError("The homogeneous matching matrix has a zero basis column.")
 normalized = mp.matrix([
  [matrix[i, j] / norms[j] for j in range(matrix.cols)]
  for i in range(matrix.rows)
 ])
 singular_values = list(mp.svd(normalized, compute_uv=False))
 return dict(
  singular_values_column_normalized=[str(value) for value in singular_values],
  sigma_min_column_normalized=str(singular_values[-1]),
  sigma_max_column_normalized=str(singular_values[0]),
  sigma_min_over_sigma_max=str(singular_values[-1] / singular_values[0]),
 )

def get_horizon(match='6',eps='0.001',order=20,fraction='0.045',force=False):
 tag=lambda x:mp.nstr(mp.mpf(x),18).replace('.','p')
 path=ROOT/'results'/('horizon_to_'+tag(match)+'_eps'+tag(eps)+'_n'+str(order)+'.json')
 if path.exists() and not force and not os.environ.get('LU_RECOMPUTE'):
  d=json.loads(path.read_text());return mp.matrix(d['endpoint']),d
 H=ep.hor_value(HORIZON,eps)
 rh=mp.mpf(str(q.bg.RH))
 target=[str(rh+mp.mpf(eps))]+[str(rh*mp.mpf(t)) for t in ['1.01','1.1','1.3','1.5','1.8','2','3','4','5']]+[str(match)]
 out,records,run=integrate(rh+mp.mpf(eps),match,H,order=order,fraction=fraction,targets=target,verbose=True)
 d=dict(start=str(rh+mp.mpf(eps)),match=str(match),endpoint=matstrings(out),run=run,records=[dict(r=str(r),basis=matstrings(v)) for r,v in records])
 path.write_text(json.dumps(d,indent=2)+'\n');return out,d

def match_problem(outer='28',match='6',eps='0.001',integration_order=20,asym_order=24,fraction='0.045'):
 H,hd=get_horizon(match,eps,integration_order,fraction)
 O0=ep.asym_value(ASY,outer,asym_order)
 O,records,run=integrate(outer,match,O0,order=integration_order,fraction=fraction,targets=[match,'8','10','12','16','20','24',outer],verbose=True)
 # H c = T + b R + d1 D1 + d2 D2.
 A=mp.matrix([[H[i,j] for j in range(3)]+[-O[i,j] for j in range(1,4)] for i in range(6)])
 solution=mp.lu_solve(A,O[:,0]);c=solution[:3,:];coeff=mp.matrix([1,solution[3],solution[4],solution[5]])
 left=H*c;right=O*coeff
 err=q.maxnorm(left-right)/(1+q.maxnorm(left))
 outer_data=dict(radius=str(outer),initial_basis=matstrings(O0),matching_basis=matstrings(O),run=run,
                 basis_records=[dict(r=str(r),basis=matstrings(v)) for r,v in records])
 physical=[dict(r=str(mp.mpf(str(q.bg.RH))+mp.mpf(eps)),state=matstrings(ep.hor_value(HORIZON,eps)*c))]
 for rec in hd['records']:
  physical.append(dict(r=rec['r'],state=matstrings(mp.matrix(rec['basis'])*c)))
 for r,v in records:
  if r>mp.mpf(match):physical.append(dict(r=str(r),state=matstrings(v*coeff)))
 physical.append(dict(r=str(outer),state=matstrings(O0*coeff)))
 physical.sort(key=lambda z:mp.mpf(z['r']))
 output=dict(outer_radius=str(outer),matching_radius=str(match),epsilon=str(eps),integration_order=integration_order,
             background_outer_radius=q.metadata['outer_radius'],background_delta=q.metadata['delta'],background_time_normalization=q.metadata['A_infinity_estimate'],
             asymptotic_order=asym_order,horizon_coefficients=matstrings(c),outer_coefficients=matstrings(coeff),
             coefficient_convention=['unit_massless_source','massless_response_metric_amplitude','scaled_decaying_massive_Q0_branch','scaled_decaying_massive_Gamma_branch'],
             matching_residual=str(err),homogeneous_matching_svd=homogeneous_matching_svd(A),
             matched_state=matstrings(left),horizon_data=hd,outer_data=outer_data,physical_records=physical)
 tag=lambda x:mp.nstr(mp.mpf(x),18).replace('.','p')
 name=f'matched_R{tag(outer)}_rm{tag(match)}_eps{tag(eps)}_n{integration_order}_a{asym_order}.json'
 (ROOT/'results'/name).write_text(json.dumps(output,indent=2)+'\n')
 print('MATCHED',name,'c=',mp.nstr(c,12),'outer=',mp.nstr(coeff,12),'res=',mp.nstr(err,6),flush=True)
 return output

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--outer',default='28');p.add_argument('--match',default='6');p.add_argument('--eps',default='0.001');p.add_argument('--order',type=int,default=20);p.add_argument('--asym-order',type=int,default=24);p.add_argument('--fraction',default='0.045')
 a=p.parse_args();mp.mp.dps=85
 match_problem(a.outer,a.match,a.eps,a.order,a.asym_order,a.fraction)
