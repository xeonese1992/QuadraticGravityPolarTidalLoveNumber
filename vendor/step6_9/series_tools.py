"""Finite Laurent arithmetic used only for endpoint Frobenius expansions."""
import mpmath as mp
N=24
LOW=-12
TOL=mp.mpf('1e-65')
class Laurent:
 def __init__(self,v=0):
  if isinstance(v,Laurent):self.c=v.c.copy()
  elif isinstance(v,dict):self.c={int(k):mp.mpf(z) for k,z in v.items() if LOW<=int(k)<=N and z}
  else:self.c={0:mp.mpf(v)} if v else {}
 def clean(self):
  self.c={k:v for k,v in self.c.items() if abs(v)>TOL}
  return self
 def __add__(self,o):
  o=Laurent(o);c=self.c.copy()
  for k,v in o.c.items():c[k]=c.get(k,mp.mpf(0))+v
  return Laurent(c).clean()
 __radd__=__add__
 def __neg__(self):return Laurent({k:-v for k,v in self.c.items()})
 def __sub__(self,o):return self+-Laurent(o)
 def __rsub__(self,o):return Laurent(o)+-self
 def __mul__(self,o):
  o=Laurent(o);c={}
  for k,v in self.c.items():
   for j,w in o.c.items():
    if LOW<=k+j<=N:c[k+j]=c.get(k+j,mp.mpf(0))+v*w
  return Laurent(c).clean()
 __rmul__=__mul__
 def inv(self):
  self.clean();v=min(self.c);a=self.c[v];c={-v:1/a}
  for n in range(1,N+v+1):
   c[n-v]=-sum((self.c.get(v+k,0)*c.get(n-k-v,0) for k in range(1,n+1)),mp.mpf(0))/a
  return Laurent(c).clean()
 def __truediv__(self,o):return self*Laurent(o).inv()
 def __rtruediv__(self,o):return Laurent(o)*self.inv()
 def __pow__(self,n):
  if n<0:return self.inv()**(-n)
  out=Laurent(1);base=self
  while n:
   if n%2:out=out*base
   base=base*base;n//=2
  return out
 def d(self):return Laurent({k-1:k*v for k,v in self.c.items() if k})
 def val(self,x):return sum((v*x**k for k,v in self.c.items()),mp.mpf(0))

def evaluator(env):
 cache={}
 def ev(ex):
  if ex in cache:return cache[ex]
  if ex in env:v=env[ex]
  elif ex.is_Rational:v=Laurent(mp.mpf(int(ex.p))/int(ex.q))
  elif ex.is_Add:v=sum((ev(t) for t in ex.args),Laurent(0))
  elif ex.is_Mul:
   v=Laurent(1)
   for t in ex.args:v=v*ev(t)
  elif ex.is_Pow:v=ev(ex.base)**int(ex.exp)
  else:raise ValueError(str(ex))
  cache[ex]=v;return v
 return ev
