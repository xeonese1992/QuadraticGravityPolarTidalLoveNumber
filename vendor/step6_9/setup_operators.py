"""Exact operators reused from the verified KI system; no metric gauge fixing."""
from pathlib import Path
import sys,pickle,os
CODE_ROOT=Path(__file__).resolve().parent
ROOT=Path(os.environ.get('TLN_WORKDIR',str(CODE_ROOT))).resolve()
(ROOT/'results').mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(CODE_ROOT.parent/'step5'))
import build_and_verify as q
sp=q.sp;mp=q.mp
keys=[q.K[k] for k in ['r','a','b','ap','bp','mu']]+[q.BPP]
Lfun=sp.lambdify(keys,q.LREG,'mpmath',cse=True)
RECfun=[sp.lambdify(keys,v,'mpmath',cse=True) for v in q.RECREG]

def build_schwarzschild():
 r=q.K['r'];M=q.K['M'];f=1-2*M/r
 sub={q.K['a']:f,q.K['b']:f,q.K['ap']:sp.diff(f,r),q.K['bp']:sp.diff(f,r),q.K['mu']:1,q.BPP:sp.diff(f,r,2)}
 L=q.LREG.subs(sub).applyfunc(sp.cancel)
 Q0=q.RECREG[0].subs(sub).applyfunc(sp.cancel)
 QK=q.RECREG[1].subs(sub).applyfunc(sp.cancel)
 assert L[2:,:2]==sp.zeros(4,2)
 assert Q0[:,:2]==sp.zeros(1,2) and QK[:,:2]==sp.zeros(1,2)
 Lq=L[2:,2:]
 pr=sp.Matrix([[0,-2,0,2*r*r]])
 D=sp.Matrix.vstack(-2*Q0[:,2:]+sp.diff(f,r)*pr,-2*QK[:,2:]+sp.Matrix([[0,0,-12,0]])-2*f/r*pr).applyfunc(sp.cancel)
 assert (D.diff(r)+D*Lq-L[:2,:2]*D-L[:2,2:]).applyfunc(sp.cancel)==sp.zeros(2,4)
 C0=Q0[:,2:];C1=(C0.diff(r)+C0*Lq).applyfunc(sp.cancel)
 T=sp.Matrix.vstack(C0,C1,sp.Matrix([[0,0,1,0],[0,0,0,1]]))
 Lnew=((T.diff(r)+T*Lq)*T.inv()).applyfunc(sp.cancel)
 # x=(Q0,Q0',Gamma,Gamma'); x0'' and x2'' are the two massive equations.
 P=-Lnew.extract([1,3],[1,3]);Q=-Lnew.extract([1,3],[0,2])
 out=dict(r=r,M=M,f=f,L=L,Lq=Lq,D=D,T=T,P=P,Q=Q,Q0=Q0,QK=QK)
 with open(ROOT/'results/schwarzschild_asymptotic_operators.pkl','wb') as h:pickle.dump(out,h)
 print('P=',P,flush=True);print('Q=',Q,flush=True)
 return out

if __name__=='__main__':build_schwarzschild()
