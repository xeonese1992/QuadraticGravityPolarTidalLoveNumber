"""Continuous background evaluation, chart diagnostics and local propagation.

The background is continued from the preceding archived sample by a 30th
order Taylor step of its nonlinear equations, never by a metric fit.
"""
import csv, json
from bisect import bisect_right
from decimal import Decimal
from functools import lru_cache
import build_and_verify as q
mp=q.mp

RADII=[mp.mpf(z['r']) for z in q.records]
@lru_cache(None)
def series(index):
    row=q.records[index]
    names=['A_normalized','B','Ricci_t_t','d_Ricci_t_t_dr','Ricci_r_r']
    return q.bg.step_series(Decimal(row['r']),[Decimal(row[x]) for x in names],order=30)

def row_at(radius):
    radius=mp.mpf(radius);index=max(0,bisect_right(RADII,radius)-1)
    delta=radius-RADII[index]
    ys=[]
    for pol in series(index):
        value=mp.mpf(0)
        for v in reversed(pol.c): value=value*delta+mp.mpf(str(v))
        ys.append(value)
    row=q.records[index].copy();row['r']=mp.nstr(radius,65)
    for name,value in zip(['A_normalized','B','Ricci_t_t','d_Ricci_t_t_dr','Ricci_r_r'],ys):row[name]=mp.nstr(value,65)
    return row

DF=q.sp.lambdify([q.K[x] for x in ['r','a','b','ap','bp','mu','M']],q.K['detM'],'mpmath')
def diagnostic(radius,which):
    row=row_at(radius);r=mp.mpf(row['r']);a=mp.mpf(row['A_normalized']);b=mp.mpf(row['B']);rr=mp.mpf(row['Ricci_r_r']);rt=mp.mpf(row['Ricci_t_t'])
    u=(r*rr+(1-b)/r)/b;bp=r*rt+(1-b)/r
    return r*u-2 if which=='photon' else DF(r,a,b,a*u,bp,1,q.MREF)

def propagate(h):
    r=mp.mpf(3);end=mp.mpf('3.1')
    z=q.matrices(row_at(r));Y=mp.matrix([[int(j==i) for j in range(6)] for i in range(3)])
    D=mp.matrix([[int(j==i+3) for j in range(6)] for i in range(3)])
    w=q.values(z['Mi'])*(D-q.values(z['C'])*Y)
    state=q.values(z['Ti'])*mp.matrix(list(Y.tolist())+list(w.tolist()))
    SS=mp.eye(3);canonical=[]
    while r<end-mp.mpf('1e-60'):
        z=q.matrices(row_at(r));step=min(h,end-r)
        # Independently transport the reduced master system and original state.
        yc=[Y,D];sc=[state]
        # Six-order radial Taylor integrator: all used coefficient derivatives
        # are available exactly from the seven-order arithmetic in the builder.
        for n in range(5):
            f=mp.zeros(3,6)
            for k in range(n+1): f+=q.coeff(z['P'],k)*(n-k+1)*yc[n-k+1]+q.coeff(z['Q'],k)*yc[n-k]
            yc.append(-f/((n+1)*(n+2)))
        for n in range(6):
            sc.append(sum((q.coeff(z['L'],k)*sc[n-k] for k in range(n+1)),mp.zeros(6,6))/(n+1))
        transport=q.scale(q.sub(q.scale(q.eye(3),z['c'].d()/z['c']),z['P']),mp.mpf(1)/2)
        tc=[SS]
        for n in range(6):tc.append(sum((q.coeff(transport,k)*tc[n-k] for k in range(n+1)),mp.zeros(3,3))/(n+1))
        if abs(r-3)<mp.mpf('1e-60'):
            canonical.append(dict(r=str(r),S=[[str(x) for x in row] for row in SS.tolist()],V=[[mp.nstr(x,24) for x in row] for row in (SS**-1*q.values(z['W'])*SS).tolist()]))
        Y=sum((v*step**k for k,v in enumerate(yc)),mp.zeros(3,6))
        D=sum((k*yc[k]*step**(k-1) for k in range(1,len(yc))),mp.zeros(3,6))
        state=sum((v*step**k for k,v in enumerate(sc)),mp.zeros(6,6))
        SS=sum((v*step**k for k,v in enumerate(tc)),mp.zeros(3,3))
        r+=step
    z=q.matrices(row_at(end));w=q.values(z['Mi'])*(D-q.values(z['C'])*Y)
    reconstructed=q.values(z['Ti'])*mp.matrix(list(Y.tolist())+list(w.tolist()))
    agreement=q.maxnorm(reconstructed-state)/(1+q.maxnorm(state))
    VV=SS**-1*q.values(z['W'])*SS
    canonical.append(dict(r=str(end),S=[[mp.nstr(x,24) for x in row] for row in SS.tolist()],V=[[mp.nstr(x,24) for x in row] for row in VV.tolist()]))
    return dict(step=str(h),reduced_vs_original_state_relative=str(agreement),canonical=canonical),Y,SS,VV

def main():
    ph=mp.findroot(lambda r:diagnostic(r,'photon'),(mp.mpf('1.41'),mp.mpf('1.45')),tol=mp.mpf('1e-45'))
    vm=mp.findroot(lambda r:diagnostic(r,'detM'),(mp.mpf('1.92'),mp.mpf('1.99')),tol=mp.mpf('1e-45'))
    print('Photon radius',ph,flush=True);print('Velocity-map zero',vm,flush=True)
    # A second master chart retains Psi and Gamma but uses P2 in place of eta.
    alt=q.matrices(row_at(vm),alternate=True);altcheck=q.verify(alt)
    print('Alternate chart determinant',alt['detM'],'residual',altcheck['maximum_normalized'],flush=True)
    at3=q.matrices(row_at(mp.mpf(3)));check3=q.verify(at3)
    example=dict(r='3',A=mp.nstr(at3['a'].c[0],24),B=mp.nstr(at3['b'].c[0],24),P_star=q.jsonmat(at3['Ps']),Q_star=q.jsonmat(at3['Qs']),V_with_S3_identity=q.jsonmat(at3['W']),checks=check3)
    # At the photon-sphere location the unsolved background equation cancels
    # the apparent pole in L and the curvature reconstruction coefficients.
    near=q.matrices(row_at(ph+mp.mpf('1e-12')))
    photest=dict(r=str(ph+mp.mpf('1e-12')),max_L=str(q.maxnorm(q.values(near['L']))),checks=q.verify(near))
    coarse,Yc,Sc,Vc=propagate(mp.mpf('0.01'));fine,Yf,Sf,Vf=propagate(mp.mpf('0.005'))
    print('Coarse local propagation',coarse['reduced_vs_original_state_relative'],flush=True)
    print('Fine local propagation',fine['reduced_vs_original_state_relative'],flush=True)
    result=dict(photon_radius=str(ph),photon_pole='removable using the unsolved nonlinear background equation',photon_near_check=photest,
                velocity_map_zero=str(vm),alternate_master_fields=['Psi_KI','P2','Gamma'],alternate_detM=str(alt['detM']),alternate_checks=altcheck,
                alternate_Pstar=q.jsonmat(alt['Ps']),alternate_Qstar=q.jsonmat(alt['Qs']),example=example,
                propagation_runs=[coarse,fine],propagation_refinement=dict(Y=str(q.maxnorm(Yf-Yc)/(1+q.maxnorm(Yf))),S=str(q.maxnorm(Sf-Sc)/(1+q.maxnorm(Sf))),V=str(q.maxnorm(Vf-Vc)/(1+q.maxnorm(Vf)))))
    (q.ROOT/'results/local_checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print('Saved local checks',flush=True)

if __name__=='__main__': main()
