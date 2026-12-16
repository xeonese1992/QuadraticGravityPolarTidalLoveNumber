"""Three horizon-regular columns and six asymptotic columns."""
from pathlib import Path
from decimal import Decimal as D,getcontext
import json,pickle
import setup_operators as op
import series_tools as st
q=op.q;mp=q.mp;sp=q.sp
ROOT=op.ROOT

def horizon_polys(order):
 bg=q.bg;getcontext().prec=int(q.metadata.get("working_digits",90))+10;delta=D(q.metadata['delta'])
 ac=[D(0),D(1)];bc=[D(0),(1+delta)/bg.RH]
 for n in range(2,order+1):
  bg.N=n+2;r=bg.P([bg.RH,1]);A=bg.P(ac);B=bg.P(bc)
  f1,f2=bg.eqs(A,B,r);y1=f1.c[n];y2=f2.c[n+1]
  f1,f2=bg.eqs(bg.P(ac+[D(1)]),B,r);m11=f1.c[n]-y1;m21=f2.c[n+1]-y2
  f1,f2=bg.eqs(A,bg.P(bc+[D(1)]),r);m12=f1.c[n]-y1;m22=f2.c[n+1]-y2
  det=m11*m22-m12*m21
  ac.append((-y1*m22+y2*m12)/det);bc.append((-m11*y2+m21*y1)/det)
 return [[mp.mpf(str(v)) for v in a] for a in [ac,bc]]

def build_horizon(order=14,save=True):
 mp.mp.dps=int(q.metadata.get("working_digits",90));st.N=order+10;st.TOL=mp.power(10,-mp.mp.dps+18)
 ac,bc=horizon_polys(order+8)
 A=st.Laurent(dict(enumerate(ac)));B=st.Laurent(dict(enumerate(bc)));R=st.Laurent({0:mp.mpf(str(q.bg.RH)),1:1})
 ev=st.evaluator({q.K['r']:R,q.K['a']:A,q.K['b']:B,q.K['ap']:A.d(),q.K['bp']:B.d(),q.K['mu']:st.Laurent(1),q.BPP:B.d().d()})
 LL=[[ev(e) for e in q.LREG.row(i)] for i in range(6)]
 assert min(k for row in LL for v in row for k in v.c)>=-1
 coeff=[mp.matrix([[v.c.get(k-1,0) for v in row] for row in LL]) for k in range(order+2)]
 residue=coeff[0]
 # Free data are (W_h,P2_h,Gamma_h). The other three follow from rows 0,2,5.
 free=[1,2,4];dependent=[0,3,5];rows=[0,2,5]
 H0=mp.zeros(6,3)
 for j,i in enumerate(free):H0[i,j]=1
 extract=lambda rr,cc:mp.matrix([[residue[i,j] for j in cc] for i in rr])
 dep=-(extract(rows,dependent)**-1)*extract(rows,free)
 for i,index in enumerate(dependent):
  for j in range(3):H0[index,j]=dep[i,j]
 assert q.maxnorm(residue*H0)<mp.mpf('1e-60')
 HH=[H0]
 for n in range(1,order+1):
  rhs=sum((coeff[k]*HH[n-k] for k in range(1,n+1)),mp.zeros(6,3))
  HH.append((n*mp.eye(6)-residue)**-1*rhs)
 # Direct EF regularity requires U+V=0 and Q0+P2=0 at x=0.
 recons=[[[ev(e) for e in mat.row(0)]][0] for mat in q.RECREG]
 ef=[]
 for col in range(3):
  sj=[st.Laurent({n:HH[n][i,col] for n in range(len(HH))}) for i in range(6)]
  hsum=2*sj[0]-4*R**2*sj[4]
  q0=sum((v*s for v,s in zip(recons[0],sj)),st.Laurent(0))
  ef.append(dict(metric_horizon_sum=mp.nstr(hsum.c.get(0,0),20),ricci_horizon_sum=mp.nstr((q0+sj[2]).c.get(0,0),20)))
 out=dict(order=order,background_delta=q.metadata['delta'],background_time_normalization=q.metadata['A_infinity_estimate'],A_coeff=[str(v) for v in ac],B_coeff=[str(v) for v in bc],
          residue=[[str(v) for v in row] for row in residue.tolist()],regular_coefficients=[[[str(v) for v in row] for row in mat.tolist()] for mat in HH],
          free_horizon_data=['W_h','P2_h','Gamma_h'],EF_regular_checks=ef)
 if save:(ROOT/'results/horizon_basis.json').write_text(json.dumps(out,indent=2)+'\n')
 # The repeated indicial roots make numerical QR eigenvalue solvers fragile.
 # Newton power sums check the characteristic polynomial without that step.
 moments=[sum(((residue**n)[i,i] for i in range(6)),mp.mpf(0)) for n in range(1,7)]
 assert max(abs(v-3*(-1)**n) for n,v in enumerate(moments,1))<mp.mpf('1e-60')
 print('Horizon indicial polynomial: rho^3*(rho+1)^3; three regular columns verified',flush=True)
 print('H0',mp.nstr(H0,10),flush=True);print('EF conditions',ef,flush=True)
 return out

def hor_value(data,eps):
 eps=mp.mpf(eps);cs=[mp.matrix([[mp.mpf(v) for v in row] for row in z]) for z in data['regular_coefficients']]
 return sum((mat*eps**n for n,mat in enumerate(cs)),mp.zeros(6,3))

def asym_coeff(mat,r,M,mass,n):
 z=sp.Symbol('z');out=[mp.zeros(mat.rows,mat.cols) for _ in range(n+1)]
 for i in range(mat.rows):
  for j in range(mat.cols):
   num,den=sp.fraction(sp.cancel(mat[i,j].subs(r,1/z)))
   np=sp.Poly(num,z);dp=sp.Poly(den,z)
   aa={k[0]:mp.mpf(str(v.subs(M,sp.Float(str(mass),100)).evalf(100))) for k,v in np.terms()}
   bb={k[0]:mp.mpf(str(v.subs(M,sp.Float(str(mass),100)).evalf(100))) for k,v in dp.terms()}
   lead=min(bb);assert min(aa,default=lead)>=lead
   cc=[]
   for k in range(n+1):
    cc.append((aa.get(k+lead,0)-sum((bb.get(lead+l,0)*cc[k-l] for l in range(1,k+1)),mp.mpf(0)))/bb[lead])
    out[k][i,j]=cc[-1]
 return out

def build_asym(order=28,mass=None):
 if not (ROOT/'results/schwarzschild_asymptotic_operators.pkl').exists():op.build_schwarzschild()
 d=pickle.load(open(ROOT/'results/schwarzschild_asymptotic_operators.pkl','rb'));M=q.MREF if mass is None else mp.mpf(mass)
 pc=asym_coeff(d['P'],d['r'],d['M'],M,order+3);qc=asym_coeff(d['Q'],d['r'],d['M'],M,order+3)
 assert q.maxnorm(qc[0]+mp.eye(2))<mp.mpf('1e-50')
 assert q.maxnorm(pc[1]-2*mp.eye(2))<mp.mpf('1e-50')
 branches={}
 for sig in [-1,1]:
  p=-1+sig*M
  # Equation for v after w=exp(sig*r) r^p v; powers are r^-k.
  aa=[z.copy() for z in pc];aa[0]+=2*sig*mp.eye(2);aa[1]+=2*p*mp.eye(2)
  bb=[qc[k]+sig*pc[k] for k in range(len(qc))];bb[0]+=mp.eye(2);bb[1]+=2*sig*p*mp.eye(2);bb[2]+=(p*p-p)*mp.eye(2)
  for k in range(1,len(bb)):bb[k]+=p*pc[k-1]
  assert q.maxnorm(bb[1])<mp.mpf('1e-50')
  vv=[mp.eye(2)]
  for n in range(1,order+1):
   power=n+1;known=mp.zeros(2)
   for j,V in enumerate(vv):
    if power==j+2:known+=j*(j+1)*V
    k=power-j-1
    if k>=0:known+=-j*aa[k]*V
    k=power-j
    if k>=0:known+=bb[k]*V
   vv.append(known/(2*sig*n))
  branches[str(sig)]=dict(power=str(p),coefficients=[[[str(v) for v in row] for row in mat.tolist()] for mat in vv])
 out=dict(order=order,mass=str(M),variables=['Q0','Gamma'],branches=branches,
          asymptotic_form='exp(sigma*r) * r**(-1+sigma*M) * sum V_n/r**n; columns have V_0=I_2')
 (ROOT/'results/asymptotic_basis.json').write_text(json.dumps(out,indent=2)+'\n')
 return out

def asym_value(data,r,order=None,sigma=-1):
 d=pickle.load(open(ROOT/'results/schwarzschild_asymptotic_operators.pkl','rb'));r=mp.mpf(r);M=mp.mpf(data['mass'])
 branch=data['branches'][str(sigma)];p=mp.mpf(branch['power']);order=data['order'] if order is None else order
 vv=[mp.matrix([[mp.mpf(v) for v in row] for row in z]) for z in branch['coefficients'][:order+1]]
 v=sum((V/r**n for n,V in enumerate(vv)),mp.zeros(2));vp=sum((-n*V/r**(n+1) for n,V in enumerate(vv)),mp.zeros(2))
 w=v;wp=(sigma+p/r)*v+vp # common endpoint exponential/power is scaled out
 xx=mp.matrix([list(w[0,:]),list(wp[0,:]),list(w[1,:]),list(wp[1,:])])
 tf=sp.lambdify([d['r'],d['M']],d['T'],'mpmath',cse=True);df=sp.lambdify([d['r'],d['M']],d['D'],'mpmath',cse=True)
 curv=tf(r,M)**-1*xx;metric=df(r,M)*curv
 massive=mp.matrix(metric.tolist()+curv.tolist())
 z=sp.Symbol('z');Q2=(3*z*z-1)*sp.log((z+1)/(z-1))/4-sp.Rational(3,2)*z
 hr=sp.Rational(5,8)/d['M']**3*(z*z-1)*sp.diff(Q2,z,2)
 hr=hr.subs(z,d['r']/d['M']-1)
 hfun=sp.lambdify([d['r'],d['M']],hr,'mpmath');hpfun=sp.lambdify([d['r'],d['M']],sp.diff(hr,d['r']),'mpmath')
 L=sp.lambdify([d['r'],d['M']],d['L'],'mpmath',cse=True)(r,M)
 resp=hfun(r,M);respp=hpfun(r,M);kr=(respp-L[0,0]*resp)/L[0,1]
 source=mp.matrix([r*(r-2*M),r*r-2*M*M,0,0,0,0]);response=mp.matrix([resp,kr,0,0,0,0])
 return mp.matrix([list(source),list(response)]+[list(massive[:,j]) for j in range(2)]).T

if __name__=='__main__':
 mp.mp.dps=90;build_horizon();build_asym();print('Saved endpoint bases',flush=True)
