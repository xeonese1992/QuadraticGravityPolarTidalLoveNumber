"""Non-Schwarzschild black hole in Einstein-Weyl gravity.

Action: R - alpha*C^2, alpha=1/2; mu=1; horizon radius=1; G=1.
Method: Lu, Perkins, Pope and Stelle, arXiv:1502.01028, horizon
shooting, implemented in equivalent regular Ricci-eigenvalue variables.
Metric equations cross-checked against Eqs. (13)-(14) of arXiv:2412.15037.

Numerics use Python Decimal and Taylor-series automatic differentiation.
No analytic Yukawa profile is inserted into the interior solution. At the
finite outer boundary only a decaying-mode Robin condition is imposed.
Independent outer-radius convergence is needed to control this boundary
approximation. Decimal precision does not equal global solution accuracy.

Run: python hairy_background.py --output-dir rerun
Dependencies for export/plot: numpy, matplotlib. Solver: standard library.
"""

from decimal import Decimal as D, getcontext
import time
getcontext().prec=50
N=0
RH=D(1)  # Internal coordinate rho=m2*r; physical horizon remains fixed.

def dec(v):
 return v if isinstance(v,D) else D(str(v))
class P:
 def __init__(self,c):
  if not isinstance(c,(list,tuple)): c=[c]
  self.c=[dec(x) for x in c[:N+1]]+[D(0)]*max(0,N+1-len(c))
 def __add__(self,o):
  if not isinstance(o,P): o=P(o)
  return P([a+b for a,b in zip(self.c,o.c)])
 __radd__=__add__
 def __neg__(self): return P([-a for a in self.c])
 def __sub__(self,o): return self+-P(o) if not isinstance(o,P) else self+-o
 def __rsub__(self,o): return -self+o
 def __mul__(self,o):
  if not isinstance(o,P): return P([a*dec(o) for a in self.c])
  c=[D(0)]*(N+1)
  for i,a in enumerate(self.c):
   if a:
    for j,b in enumerate(o.c[:N+1-i]):
     if b: c[i+j]+=a*b
  return P(c)
 __rmul__=__mul__
 def __truediv__(self,o):
  if not isinstance(o,P): return P([a/dec(o) for a in self.c])
  c=[D(0)]*(N+1)
  for i in range(N+1):
   c[i]=(self.c[i]-sum((o.c[j]*c[i-j] for j in range(1,i+1)),D(0)))/o.c[0]
  return P(c)
 def __rtruediv__(self,o): return P(o)/self
 def __pow__(self,n):
  out=P(1)
  for _ in range(n):out=out*self
  return out
 def diff(self):return P([(i+1)*self.c[i+1] for i in range(N)])
 def eval(self,h):
  out=D(0)
  for a in reversed(self.c):out=out*h+a
  return out

def eqs(A,B,r):
 ap=A.diff(); bp=B.diff()
 e1=2*r*r*A*B*A.diff().diff()+r*A*ap*(r*bp+4*B)-r*r*B*ap*ap+4*A*A*(r*bp+B-1)
 e2=2*r*r*A*A*B*(r*ap-2*A)*B.diff().diff()-bp*(4*r*A**3-r*A*B*(r*r*ap*ap+2*r*A*ap+4*A*A))-4*A*A*B*(r**3*ap+A*(r*r+2))-B*B*(r**3*ap**3-3*r*r*A*ap*ap-8*A**3)+3*r*r*A**3*bp*bp+4*r*r*A**3
 return e1,e2

def horizon(delta,order=18,eps=D('.001')):
 global N
 ac=[D(0),D(1)]; bc=[D(0),(1+delta)/RH]
 for n in range(2,order+1):
  N=n+2
  r=P([RH,1]); A=P(ac); B=P(bc)
  f1,f2=eqs(A,B,r); y1=f1.c[n];y2=f2.c[n+1]
  ua=ac+[D(1)]; ub=bc+[D(1)]
  f1,f2=eqs(P(ua),B,r); m11=f1.c[n]-y1;m21=f2.c[n+1]-y2
  f1,f2=eqs(A,P(ub),r); m12=f1.c[n]-y1;m22=f2.c[n+1]-y2
  det=m11*m22-m12*m21
  ac.append((-y1*m22+y2*m12)/det)
  bc.append((-m11*y2+m21*y1)/det)
 N=order
 A=P(ac);B=P(bc); r=RH+eps
 aval=A.eval(eps);bval=B.eval(eps); ap=A.diff().eval(eps);bp=B.diff().eval(eps);bpp=B.diff().diff().eval(eps)
 U=bp/r+(bval-1)/r**2
 Z=bpp/r-2*(bval-1)/r**3
 V=(bval-1)/r**2+bval*ap/(r*aval)
 return r,[aval,bval,U,Z,V]

def rhs(r,y):
 A,B,U,Z,V=y
 a=(r*V+(1-B)/r)/B
 bp=r*U+(1-B)/r
 W=-(U+V)/2
 vp=-a*(V-U)/2-(U+3*V)/r
 S=U*U+V*V+2*W*W
 J=U*V+B*a/r*(V-W)
 c=bp/2+B*a/2+2*B/r
 zz=(U-2*J+S/2-c*Z+B*a*a*(U-V)/2)/B
 return [A*a,bp,Z,zz,vp]

def step_series(r,y,order=30):
 global N
 co=[[z] for z in y]
 for k in range(order):
  N=k
  out=rhs(P([r,1]),[P(c) for c in co])
  for c,v in zip(co,out):c.append(v.c[k]/(k+1))
 N=order
 return [P(c) for c in co]

def integrate(delta,R=D(24),order=30,eps=D('.001'),horder=18,store=False):
 r,y=horizon(delta,horder,eps)
 records=[(r,y.copy())]
 count=0;t=time.time()
 while r<R:
  h=min(D('.07')*(r-RH),D('.35'),R-r)
  ss=step_series(r,y,order)
  y=[s.eval(h) for s in ss];r+=h;count+=1
  if store:records.append((r,y.copy()))
  if y[1]<=0 or abs(y[2])>100: raise RuntimeError('bad shot')
 M=r*(1-y[1])/2
 residual=y[3]+(1+(1+M)/r)*y[2]
 return residual,y,records,count,time.time()-t

# Independent checks of the original metric equations and unused radial
# component of the Ricci-tensor field equation (mu=1).
def diagnostics(r,y):
    A,B,U,Z,V=y
    dy=rhs(r,y)
    bp=dy[1]; vp=dy[4]
    a=(r*V+(1-B)/r)/B
    ap=(V+r*vp-bp/r-(1-B)/r**2)/B-a*bp/B
    App=A*(ap+a*a); P1=A*a
    bpp=U+r*Z-bp/r-(1-B)/r**2
    W=-(U+V)/2
    Ugeom=-B*(ap+a*a/2)/2-a*bp/4-B*a/r
    Vgeom=-B*(ap+a*a/2)/2-a*bp/4-bp/r
    Wgeom=(1-B)/r**2-(B*a+bp)/(2*r)
    scalar=Ugeom+Vgeom+2*Wgeom
    terms=[2*r*r*A*A*B*(r*P1-2*A)*bpp,
           -bp*(4*r*A**3-r*A*B*(r*r*P1*P1+2*r*A*P1+4*A*A)),
           -4*A*A*B*(r**3*P1+A*(r*r+2)),
           -B*B*(r**3*P1**3-3*r*r*A*P1*P1-8*A**3),
           3*r*r*A**3*bp*bp,4*r*r*A**3]
    metric_residual=sum(terms)/sum(abs(x) for x in terms)
    vpp=-ap*(V-U)/2-a*(vp-Z)/2-(Z+3*vp)/r+(U+3*V)/r**2
    c=bp/2+B*a/2+2*B/r
    boxv=B*vpp+c*vp-B*a*a*(V-U)/2-4*B*(V-W)/r**2
    jr=(U+B*a/r)*U-bp*W/r
    sq=U*U+V*V+2*W*W
    radial_residual=boxv-V+2*jr-sq/2
    ktr=-B*(ap+a*a/2)/2-a*bp/4
    kt=-B*a/(2*r);kr=-bp/(2*r);ks=(1-B)/r**2
    kretschmann=4*(ktr*ktr+2*kt*kt+2*kr*kr+ks*ks)
    return {'R':scalar,'metric_equation_relative_residual':metric_residual,
            'radial_field_equation_residual':radial_residual,
            'Ricci_squared':sq,'Kretschmann':kretschmann}

def shoot(R,x0,x1,order=30,eps=D('.001'),horder=18,verbose=True):
    f0=integrate(x0,R,order,eps,horder)[0]
    for _ in range(12):
        f1=integrate(x1,R,order,eps,horder)[0]
        if verbose:print('R=',R,'delta=',x1,'boundary residual=',f1,flush=True)
        if abs(f1)<D('1e-27'):return x1
        x2=x1-f1*(x1-x0)/(f1-f0)
        if abs(x2-x1)<D('1e-36'):return x2
        x0,f0,x1=x1,f1,x2
    raise RuntimeError('Shooting did not converge.')

def export_solution(delta,R,records,output_dir,metadata=None):
    """Export metric, curvature diagnostics, a plot, and run metadata."""
    import csv,json
    from pathlib import Path
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out=Path(output_dir);out.mkdir(parents=True,exist_ok=True)
    rend,yend=records[-1]
    mass=rend*(1-yend[1])/2
    normalization=yend[0]/yend[1]
    # At finite R this normalization has a residual massive-tail error.
    header=['r','A_normalized','B','A_raw','Ricci_t_t','d_Ricci_t_t_dr',
            'Ricci_r_r','Ricci_squared','Kretschmann','Ricci_scalar',
            'metric_equation_relative_residual','radial_field_equation_residual']
    residual_max={k:D(0) for k in ['R','metric_equation_relative_residual',
                                  'radial_field_equation_residual']}
    with (out/'hairy_background_data.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(header)
        for r,y in records:
            A,B,U,Z,V=y;g=diagnostics(r,y)
            writer.writerow([str(x) for x in [r,A/normalization,B,A,U,Z,V,
                g['Ricci_squared'],g['Kretschmann'],g['R'],
                g['metric_equation_relative_residual'],g['radial_field_equation_residual']]])
            for key in residual_max:residual_max[key]=max(residual_max[key],abs(g[key]))
    arr=np.array([[float(r),*[float(x) for x in y]] for r,y in records])
    r=arr[:,0];A=arr[:,1]/float(normalization);B=arr[:,2];U=arr[:,3];Z=arr[:,4]
    mask=(r>=14)&(r<=22)&(U>0)
    decay_fit=None
    if np.sum(mask)>2:
        decay_fit=-np.polyfit(r[mask],np.log(r[mask]**(1+float(mass))*U[mask]),1)[0]
    summary={'action':'R - alpha*C^2; alpha=1/2; R=0 black-hole branch',
             'mu':1,'horizon_radius':1,'G':1,'delta':str(delta),
             'outer_radius':str(R),'finite_radius_mass':str(mass),
             'mass_definition':'r*(1-B)/2 evaluated at the finite outer boundary; approaches ADM mass',
             'A_infinity_estimate':str(normalization),
             'temperature_estimate':str(((1+delta)/normalization).sqrt()/(4*D(str(np.pi)))),
             'horizon_Ricci_squared':str(4*delta*delta),
             'boundary_condition':'Z + (1+(1+M_R)/R)*U = 0; approximate decaying massive mode',
             'maximum_equation_residuals':{k:str(v) for k,v in residual_max.items()},
             'curvature_corrected_exponential_fit_14_to_22':decay_fit,
             'fit_definition':'log(r**(1+M)*R^t_t) = constant - fitted_mu*r',
             'mass_accuracy':'Use convergence across outer radii; digits in raw Decimal values are not accuracy claims.'}
    if metadata:summary.update(metadata)
    (out/'hairy_background_results.json').write_text(json.dumps(summary,indent=2)+'\n')
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(1,2,figsize=(12,4.7),constrained_layout=True)
    ax[0].plot(r,A,color='#2156a5',lw=2.3,label=r'$A(r)$, hairy')
    ax[0].plot(r,B,color='#e07820',lw=2.3,label=r'$B(r)$, hairy')
    ax[0].plot(r,1-1/r,color='#7b8796',ls='--',lw=1.5,label='Schwarzschild, same horizon')
    ax[0].set(xlim=(1,10),ylim=(0,1.02),xlabel=r'$r/r_h$',ylabel='Metric function',
              title='Nonlinear exterior from horizon shooting')
    ax[0].legend(frameon=False,fontsize=9,loc='lower right');ax[0].grid(alpha=.18)
    use=(r>=2)&(r<=22)&(U>0)
    ax[1].semilogy(r[use],r[use]*U[use],color='#2156a5',lw=2.3,label=r'$r\,R^t{}_t$ (numerical)')
    j=np.argmin(abs(r-12));prefactor=r[j]*U[j]*np.exp(r[j])
    ax[1].semilogy(r[use],prefactor*np.exp(-r[use]),color='#7b8796',ls='--',lw=1.5,
                   label=r'Reference $C e^{-r}$')
    ax[1].set(xlabel=r'$r/r_h$',ylabel='Massive curvature signal',
              title='Decaying Yukawa-like tail')
    ax[1].legend(frameon=False,fontsize=9);ax[1].grid(alpha=.18,which='both')
    fig.suptitle(r'$\alpha=1/2,\quad \mu r_h=1,\quad M/r_h\simeq0.275535$',fontsize=13)
    fig.savefig(out/'hairy_background_plot.png',dpi=190)
    plt.close(fig)
    return summary

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',default='rerun')
    parser.add_argument('--outer-radius',default='28')
    parser.add_argument('--digits',type=int,default=50)
    parser.add_argument('--taylor-order',type=int,default=30)
    parser.add_argument('--horizon-order',type=int,default=18)
    parser.add_argument('--epsilon',default='.001')
    parser.add_argument('--seed',default='.36330187862793009670821119506165240308803790160674')
    parser.add_argument('--full-continuation',action='store_true',
                        help='Repeat the original root search through R=12,16,20,24,28.')
    args=parser.parse_args();getcontext().prec=args.digits
    opts={'order':args.taylor_order,'eps':D(args.epsilon),'horder':args.horizon_order}
    R=D(args.outer_radius)
    if args.full_continuation:
        delta=shoot(D(12),D('.3633018'),D('.3633020'),**opts)
        for boundary in [D(16),D(20),D(24),R]:
            delta=shoot(boundary,delta-D('1e-16'),delta,**opts)
    else:
        seed=D(args.seed)
        delta=shoot(R,seed-D('1e-30'),seed+D('1e-30'),**opts)
    residual,y,records,steps,seconds=integrate(delta,R,store=True,**opts)
    result=export_solution(delta,R,records,args.output_dir,
              {'working_decimal_digits':args.digits,'Taylor_order':args.taylor_order,
               'horizon_series_order':args.horizon_order,'horizon_offset':args.epsilon,
               'steps':steps,'boundary_residual':str(residual)})
    print('Mass estimate:',result['finite_radius_mass'])
    print('Saved results to',args.output_dir)
