"""Evaluate the archived static KI reduction on the archived numerical Lu BH.

No tidal BVP or horizon Frobenius basis is solved here (steps 3--5 only).
All derivatives use Taylor arithmetic on the nonlinear background equations.
"""
from pathlib import Path
import argparse, csv, json, pickle, sys, importlib.util, time
import sympy as sp
import mpmath as mp

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT.parent / 'prior_calculations'
KIROOT = SOURCE / 'KI_Lu_hairy_BH_calculations'
BGROOT = SOURCE / 'hairy_background_calculation/hairy_background'
mp.mp.dps = 70
ORDER = 7

class Jet:
    def __init__(self, value=0):
        if isinstance(value, Jet): self.c = value.c.copy()
        elif isinstance(value, (list, tuple)):
            self.c = [mp.mpf(v) for v in value[:ORDER+1]]
            self.c += [mp.mpf(0)] * (ORDER+1-len(self.c))
        else: self.c = [mp.mpf(value)] + [mp.mpf(0)] * ORDER
    def __add__(self, other):
        other = Jet(other)
        return Jet([a+b for a,b in zip(self.c,other.c)])
    __radd__=__add__
    def __neg__(self): return Jet([-a for a in self.c])
    def __sub__(self, other): return self + -Jet(other)
    def __rsub__(self, other): return Jet(other) + -self
    def __mul__(self, other):
        other=Jet(other)
        return Jet([sum((self.c[k]*other.c[n-k] for k in range(n+1)),mp.mpf(0)) for n in range(ORDER+1)])
    __rmul__=__mul__
    def __truediv__(self, other):
        other=Jet(other); c=[]
        for n in range(ORDER+1):
            c.append((self.c[n]-sum((other.c[k]*c[n-k] for k in range(1,n+1)),mp.mpf(0)))/other.c[0])
        return Jet(c)
    def __rtruediv__(self, other): return Jet(other)/self
    def __pow__(self, n):
        if n<0: return (Jet(1)/self)**(-n)
        out=Jet(1); base=self
        while n:
            if n%2: out=out*base
            base=base*base; n//=2
        return out
    def d(self): return Jet([(n+1)*self.c[n+1] for n in range(ORDER)])
    def sqrt(self):
        c=[mp.sqrt(self.c[0])]
        for n in range(1,ORDER+1):
            c.append((self.c[n]-sum((c[k]*c[n-k] for k in range(1,n)),mp.mpf(0)))/(2*c[0]))
        return Jet(c)

def evaluator(env):
    cache={}
    def ev(expr):
        if expr in cache: return cache[expr]
        if expr in env: v=env[expr]
        elif expr.is_Rational: v=Jet(mp.mpf(int(expr.p))/int(expr.q))
        elif expr.is_Add: v=sum((ev(t) for t in expr.args),Jet(0))
        elif expr.is_Mul:
            v=Jet(1)
            for t in expr.args: v=v*ev(t)
        elif expr.is_Pow and expr.exp.is_Integer: v=ev(expr.base)**int(expr.exp)
        else: raise ValueError('Unsupported symbolic expression '+str(expr))
        cache[expr]=v
        return v
    return ev

def jm(rows): return [[Jet(x) for x in row] for row in rows]
def eye(n): return jm([[int(i==j) for j in range(n)] for i in range(n)])
def add(a,b): return [[x+y for x,y in zip(ar,br)] for ar,br in zip(a,b)]
def neg(a): return [[-x for x in row] for row in a]
def sub(a,b): return add(a,neg(b))
def mul(a,b):
    return [[sum((a[i][k]*b[k][j] for k in range(len(b))),Jet(0)) for j in range(len(b[0]))] for i in range(len(a))]
def scale(a,b): return [[x*b for x in row] for row in a]
def der(a,n=1):
    for _ in range(n): a=[[x.d() for x in row] for row in a]
    return a
def inv(a):
    n=len(a);aug=[ar.copy()+er for ar,er in zip(a,eye(n))]
    for j in range(n):
        p=max(range(j,n),key=lambda i:abs(aug[i][j].c[0]))
        aug[j],aug[p]=aug[p],aug[j]
        pivot=aug[j][j];aug[j]=[v/pivot for v in aug[j]]
        for i in range(n):
            if i!=j:
                factor=aug[i][j]
                aug[i]=[v-factor*w for v,w in zip(aug[i],aug[j])]
    return [row[n:] for row in aug]
def block(a,rs,cs): return [[a[i][j] for j in cs] for i in rs]
def values(a): return mp.matrix([[v.c[0] for v in row] for row in a])
def evaluated(mat,ev): return [[ev(mat[i,j]) for j in range(mat.cols)] for i in range(mat.rows)]
def maxnorm(a): return max((abs(v) for v in a), default=mp.mpf(0))
def jsonmat(a): return [[mp.nstr(v.c[0],24) for v in row] for row in a]
def coeff(a,k): return mp.matrix([[v.c[k] for v in row] for row in a])
def fromcoeff(cs):
    return [[Jet([a[i,j] for a in cs]) for j in range(cs[0].cols)] for i in range(cs[0].rows)]

spec=importlib.util.spec_from_file_location('archived_background',BGROOT/'hairy_background.py')
bg=importlib.util.module_from_spec(spec);spec.loader.exec_module(bg)
K=pickle.load(open(KIROOT/'ki_polar/ki_analysis.pkl','rb'))
O=pickle.load(open(KIROOT/'ki_polar/metric_operator.pkl','rb'))
raw=json.loads((KIROOT/'hairy_polar/first_order_coefficients.json').read_text())
loc={str(K[k]):K[k] for k in ['r','a','b','ap','bp','mu']}
parse=lambda v:sp.sympify(v,locals=loc)
recons=[sp.Matrix(1,6,[parse(v) for v in raw[key]]) for key in ['Q0_coeff','QK_coeff']]
original_rows=sp.Matrix([[parse(v) for v in row] for row in raw['on_shell_rows']])
# Remove the photon-sphere 0/0 using the ORIGINAL, unsolved background equation.
# Polynomial division in B' isolates precisely its nonlinear numerator.
BPP=sp.Symbol('Bpp_regular')
PB,DB=sp.fraction(sp.cancel(K['B2']))
def regularize(expr):
    num,den=sp.fraction(sp.cancel(expr))
    if not sp.cancel(den.subs(K['ap'],2*K['a']/K['r']))==0: return expr
    quo,rem=sp.div(num,PB,K['bp'])
    return sp.cancel((quo*DB*BPP+rem)/den)
LREG=K['L'].applyfunc(regularize)
RECREG=[m.applyfunc(regularize) for m in recons]
metadata=json.loads((BGROOT/'hairy_background_results.json').read_text())
MREF=mp.mpf(metadata['finite_radius_mass'])
records=list(csv.DictReader(open(BGROOT/'hairy_background_data.csv')))

def background_jet(row):
    r=Jet([mp.mpf(row['r']),1])
    names=['A_normalized','B','Ricci_t_t','d_Ricci_t_t_dr','Ricci_r_r']
    ys=[Jet(row[name]) for name in names]
    for n in range(ORDER):
        rhs=bg.rhs(r,ys)
        for y,f in zip(ys,rhs): y.c[n+1]=f.c[n]/(n+1)
    return r,ys

def matrices(row,alternate=False):
    r,(a,b,rt,rz,rr)=background_jet(row)
    ap=a.d();bp=b.d()
    ev=evaluator({K['r']:r,K['a']:a,K['b']:b,K['ap']:ap,K['bp']:bp,K['mu']:Jet(1),K['M']:Jet(MREF),BPP:b.d().d()})
    L=evaluated(LREG,ev)
    ts=K['T'].copy()
    if alternate: ts.row_swap(1,4) # y=(Psi,P2,Gamma), w=(W,eta,Gamma')
    T=evaluated(ts,ev)
    Ti=inv(T);LK=mul(add(der(T),mul(T,L)),Ti)
    C=block(LK,range(3),range(3));MM=block(LK,range(3),range(3,6))
    NN=block(LK,range(3,6),range(3));DD=block(LK,range(3,6),range(3,6))
    Mi=inv(MM)
    JJ=add(add(mul(C,MM),der(MM)),mul(MM,DD))
    KK=add(add(der(C),mul(C,C)),mul(MM,NN))
    P=neg(mul(JJ,Mi));Q=sub(mul(mul(JJ,Mi),C),KK)
    c=(a*b).sqrt();Ps=sub(scale(P,c),scale(eye(3),c.d()));Qs=scale(Q,a*b)
    W=sub(add(scale(der(Ps),c/2),scale(mul(Ps,Ps),mp.mpf(1)/4)),Qs)
    return dict(r=r,a=a,b=b,rt=rt,rr=rr,ev=ev,L=L,T=T,Ti=Ti,C=C,MM=MM,Mi=Mi,P=P,Q=Q,c=c,Ps=Ps,Qs=Qs,W=W,
                detM=mp.det(values(MM)),photon_factor=(r*ap/a-2).c[0])

def normalized_residual(terms):
    total=sum(terms,mp.zeros(terms[0].rows,terms[0].cols))
    peak=mp.mpf(0);absolute=maxnorm(total)
    for i in range(total.rows):
        for j in range(total.cols):
            den=1+sum(abs(t[i,j]) for t in terms)
            peak=max(peak,abs(total[i,j])/den)
    return peak,absolute

def verify(z):
    # Start with SIX arbitrary local master data, then reconstruct everything.
    init0=mp.matrix([[int(j==i) for j in range(6)] for i in range(3)])
    init1=mp.matrix([[int(j==i+3) for j in range(6)] for i in range(3)])
    yc=[init0,init1]
    for n in range(ORDER-1):
        force=mp.zeros(3,6)
        for k in range(n+1):
            force+=coeff(z['P'],k)*(n-k+1)*yc[n-k+1]+coeff(z['Q'],k)*yc[n-k]
        yc.append(-force/((n+1)*(n+2)))
    y=fromcoeff(yc)
    w=mul(z['Mi'],sub(der(y),mul(z['C'],y)))
    state=mul(z['Ti'],y+w)
    back=normalized_residual([values(der(state)),-values(mul(z['L'],state))])
    r=z['r'];a=z['a'];b=z['b'];ev=z['ev']
    h=state[0];kk=state[1];gg=state[4]
    h2=[hh-4*r*r*g for hh,g in zip(h,gg)]
    q0=mul(evaluated(RECREG[0],ev),state)[0]
    qk=mul(evaluated(RECREG[1],ev),state)[0]
    radial=[h,h2,kk,q0,state[2],qk,state[3],gg]
    original=evaluated(original_rows,ev)
    jets=radial+der(radial)+der(radial,2)
    terms=[values(mul(block(original,range(13),range(8*n,8*n+8)),der(radial,n))) for n in range(3)]
    rowres=[]
    for i in range(13): rowres.append(normalized_residual([t[i:i+1,:] for t in terms]))
    # Independent metric-only operator: differentiate reconstructed metric, rebuild Ricci.
    D=O['D'];u=a.d()/a;v=b.d()/b;rt=z['rt'];rr=z['rr'];ro=-(rt+rr)/2
    env={D['r']:r,D['A']:a,D['B']:b,D['u']:u,D['v']:v,D['up']:u.d(),D['vp']:v.d(),D['alpha']:Jet(mp.mpf(1)/2),D['beta']:Jet(1)}
    for symbol,jj in zip(D['rhos'],[rt,rr,ro]):
        for n in range(3): env[sp.diff(symbol,D['r'],n)]=jj; jj=jj.d()
    eo=evaluator(env);metric=[h,h2,kk]
    curv=jm([[0]*6 for _ in range(5)]);phi=jm([[0]*6])
    for n in range(3):
        curv=add(curv,mul(evaluated(O['R'][n],eo),der(metric,n)))
        phi=add(phi,mul(evaluated(O['N'][n],eo),der(metric,n)))
    actual_curv=[q0,state[2],state[3],qk,gg]
    ricci=normalized_residual([values(curv),-values(actual_curv)])
    scalar=maxnorm(values(phi))
    mt=[]
    for n in range(3):
        mt.extend([values(mul(evaluated(O['H'][n],eo),der(metric,n))),
                   values(mul(evaluated(O['E'][n],eo),der(curv,n))),
                   values(mul(evaluated(O['S'][n],eo),der(phi,n)))])
    metric_rows=[normalized_residual([t[i:i+1,:] for t in mt]) for i in range(5)]
    return dict(state_equation=str(back[0]),ricci_definition=str(ricci[0]),scalar_absolute=str(scalar),
                original_13_rows=[str(x[0]) for x in rowres],metric_only_5_rows=[str(x[0]) for x in metric_rows],
                maximum_normalized=str(max([back[0],ricci[0]]+[x[0] for x in rowres+metric_rows])))

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--pilot',action='store_true');parser.add_argument('--stride',type=int,default=1)
    args=parser.parse_args();out=ROOT/'results';out.mkdir(exist_ok=True)
    chosen=records[::args.stride]
    if args.pilot: chosen=[min(records,key=lambda z:abs(float(z['r'])-t)) for t in [1.01,1.3,2,3,5,10,20]]
    exported=[];t0=time.time()
    for i,row in enumerate(chosen):
        z=matrices(row);checks=verify(z)
        item=dict(r=row['r'],A=row['A_normalized'],B=row['B'],P_r=jsonmat(z['P']),Q_r=jsonmat(z['Q']),
                  P_star=jsonmat(z['Ps']),Q_star=jsonmat(z['Qs']),W=jsonmat(z['W']),
                  det_velocity_map=mp.nstr(z['detM'],24),photon_factor=mp.nstr(z['photon_factor'],24),checks=checks)
        exported.append(item)
        print(f'{i+1}/{len(chosen)} r={float(row["r"]):.8g} max-res={float(checks["maximum_normalized"]):.3g} elapsed={time.time()-t0:.1f}s',flush=True)
    name='pilot' if args.pilot else 'coefficient_matrices'
    summary=dict(background=metadata,master_fields=['Psi_KI','eta','Gamma'],working_digits=mp.mp.dps,Taylor_order=ORDER,
                 residual_definition='abs(sum terms)/(1+sum abs terms), componentwise, all six arbitrary master data',
                 maximum_normalized_residual=max(float(e['checks']['maximum_normalized']) for e in exported),
                 maximum_scalar_absolute=max(float(e['checks']['scalar_absolute']) for e in exported),
                 note='W=0.5*dPstar/drstar+0.25*Pstar^2-Qstar; V=S^-1 W S, with S set by a matrix transport ODE. W is NOT generally V.',
                 records=exported)
    (out/(name+'.json')).write_text(json.dumps(summary,indent=2)+'\n')
    print('SAVED',out/(name+'.json'),flush=True)

if __name__=='__main__': main()
