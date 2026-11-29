"""Exact, rational homogeneous support extraction of all primitive rays that
may genuinely participate in a particular receiver column. Start from its
four strictly positive fully calibrated primitive coordinates. Mod out by
their span; a nonnegative combination of other actual Gamma rays can
appear iff its quotient vanishes. Any such combination enters at small
scale and is absorbed by adjusting the four strict coefficients.

This preserves EVERY possible actual coefficient fibre, never fixes one
particular decomposition. No numerical approximation or target rounding.
"""
from t10_colored_receiver import *
from native_global_balance_joint_exact import S as BASE
from sympy import Matrix
from fractions import Fraction
from math import lcm
from functools import lru_cache
from collections import Counter
import subprocess,json,sys
R0,X0=getray(0);use=[i for i,h in enumerate(X0)if h]
R0=[R0[i]for i in use];assert len(R0)==12
U0=[X0[i]for i in use]
assert [sum(1<<i for i,h in enumerate(U0)if h>>j&1)for j in range(30)]==BASE
def intmat(r):
 den=lcm(*(Fraction(v).denominator for v in r))
 return [int(v*den)for v in r]
@lru_cache(None)
def extra(start):
 J=[R0[a]for a in range(12)if start>>a&1];assert len(J)==4
 F=Matrix(J);assert F.rank()==4
 return [intmat(list(v))for v in F.nullspace()]
def ddsup(B,n):
 assert 0<=n<=32
 B=[[int(v)for v in r]+[0]*(32-n)for r in B if any(r)]
 B.extend([int(i==j)for i in range(32)]for j in range(n,32))
 a=subprocess.run(['/tmp/ico9sixpure/elevenCoords'],input=' '.join(map(str,[len(B),*(v for r in B for v in r)]))+'\n',capture_output=True,text=True,check=True).stdout
 m,r0,ct,*F=map(int,a.split());assert len(F)==33*m
 e=0
 for j in range(m):e|=F[33*j]
 assert not e>>n
 return e
@lru_cache(None)
def valdata(mask):
 R,X=getray(mask);id=[i for i,m in enumerate(X)if m.bit_count()>=2]
 R=[R[i]for i in id];X=[X[i]for i in id];n=len(R)
 f=[0]*n
 for j,s in enumerate(BASE):
  li=[i for i,m in enumerate(X)if m>>j&1]
  Q=extra(s)
  W=[[sum(a*b for a,b in zip(r,R[i]))for i in li]for r in Q]
  m=ddsup(W,len(li))
  for k,i in enumerate(li):
   if m>>k&1:f[i]|=1<<j
 assert all(m&b==m for m,b in zip(f,X))
 return R,X,f
def main():
 J=[m for m,q,a,X in json.loads((P/'t10_r2_small_cycles.json').read_text())]
 J.extend([448,577,578,4624]);out={};pr=Counter()
 for d in J:
  R,X,F=valdata(d);failed=[j for j in range(30)if d>>j&1]
  jo=failed[0];sg=[sum(a*b for a,b in zip(r,A[jo]))for r in R]
  val=[sum(1<<j for j in range(30)if any(f>>j&1 and s*k>0 for f,s in zip(F,sg)))for k in (1,-1)]
  old=[sum(1<<j for j in range(30)if any(f>>j&1 and s*k>0 for f,s in zip(X,sg)))for k in (1,-1)]
  print('receiver cut',d,'true live original rays',len(R),'exact usable surface cells',sum(z.bit_count()for z in F),'vs geometric',sum(z.bit_count()for z in X),'available in both signs', (val[0]&val[1]).bit_count(),(old[0]&old[1]).bit_count(),flush=True)
  for i in range(3):
   print(' sign ',i-1,'nonzero labels',sum(y.bit_count()>=2 and (s>0)-(s<0)==i-1 for y,s in zip(F,sg)),flush=True)
  out[d]=[R,X,F]
 (P/'gamma_value_compatibility.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':main()
