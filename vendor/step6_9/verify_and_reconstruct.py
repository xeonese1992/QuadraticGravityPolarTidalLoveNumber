"""Reconstruct physical invariant metrics and evaluate original equations."""
import json,sys,inspect
from pathlib import Path
import solve_matching as sol
q=sol.q;mp=q.mp;ROOT=sol.ROOT

# Reuse the independent original-operator test from step 5, starting this time
# with the actual matched state instead of arbitrary master initial data.
source=inspect.getsource(q.verify)
suffix=source[source.index('    back='):]
suffix=suffix.replace('[[0]*6','[[0]*1')
ns=dict(q.__dict__)
exec('def verify_state(z,state):\n'+suffix,ns)

def state_jet(z,state0):
 n=q.ORDER;cs=[state0]
 for k in range(n):
  cs.append(sum((q.coeff(z['L'],j)*cs[k-j] for j in range(k+1)),mp.zeros(6,1))/(k+1))
 return q.fromcoeff(cs)

def reconstruct_at(r,state0,check=True):
 row=sol.background_row(r)
 q.ORDER=7;z=q.matrices(row)
 sj=state_jet(z,state0)
 U=sj[0][0];W=sj[1][0];Gamma=sj[4][0];rr=z['r'];A=z['a'];B=z['b']
 V=U-4*rr**2*Gamma
 Q0=q.mul(q.evaluated(q.RECREG[0],z['ev']),sj)[0][0]
 QK=q.mul(q.evaluated(q.RECREG[1],z['ev']),sj)[0][0]
 c=(A/B).sqrt()
 result=dict(r=str(r),A=mp.nstr(A.c[0],35),B=mp.nstr(B.c[0],35),
             U=mp.nstr(U.c[0],35),V=mp.nstr(V.c[0],35),W=mp.nstr(W.c[0],35),
             P2=mp.nstr(state0[2],35),eta=mp.nstr(state0[3],35),Gamma=mp.nstr(Gamma.c[0],35),
             Q0=mp.nstr(Q0.c[0],35),QK=mp.nstr(QK.c[0],35),
             h_tt_over_Y=mp.nstr((A*U).c[0],35),h_rr_over_Y=mp.nstr((V/B).c[0],35),h_angular_over_gammaY=mp.nstr((rr**2*W).c[0],35),
             EF_h_vv=mp.nstr((A*U).c[0],35),EF_h_vr=mp.nstr((-c*U).c[0],35),EF_h_rr=mp.nstr(((U+V)/B).c[0],35),
             EF_q_rr=mp.nstr(((Q0+sj[2][0])/B).c[0],35),
             Psi_KI=mp.nstr(q.mul(q.evaluated(q.K['c0'],z['ev']),sj)[0][0].c[0],35))
 if check:result['original_equation_checks']=ns['verify_state'](z,sj)
 return result

def inspect_match(data):
 mp.mp.dps=85
 output=[];seen=set()
 for rec in data['physical_records']:
  key=mp.nstr(mp.mpf(rec['r']),25)
  if key in seen:continue
  seen.add(key)
  out=reconstruct_at(mp.mpf(rec['r']),mp.matrix(rec['state']))
  output.append(out)
 return output

if __name__=='__main__':
 p=Path(sys.argv[1]);d=json.loads(p.read_text())
 if float(d.get('background_outer_radius',28))>28:
  from run_refined import configure
  configure()
 result=inspect_match(d)
 out=p.with_name(p.stem+'_physical_metric.json');out.write_text(json.dumps(dict(source=p.name,records=result),indent=2)+'\n')
 print('Saved',out,flush=True)
 print('Maximum original-equation residual',max(float(z['original_equation_checks']['maximum_normalized']) for z in result),flush=True)
