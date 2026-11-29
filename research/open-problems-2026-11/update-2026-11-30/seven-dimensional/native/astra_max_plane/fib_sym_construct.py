"""Nearest plane in integer-valued centered binomial coordinates. No floating point, optimizer, or rank oracle."""
from math import comb,lcm
from fractions import Fraction as F
from pathlib import Path
import json,sys
def lift(N):
 m=N-2;K=lcm(*(t*(N-t)for t in range(1,N)));D=[K//((x+1)*(m+1-x)) for x in range(m+1)]
 c=D[m//2]%2 if m%2==0 else 0
 vals=[0]*(m+1)
 for x in range((m+1)//2):
  z=F(K,N*(m+1-x))-F(c,2); vals[x]=round(z);vals[m-x]=D[x]-c-vals[x]
 if m%2==0:vals[m//2]=(D[m//2]-c)//2
 b=[]
 while vals:b.append(vals[0]);vals=[u-v for v,u in zip(vals,vals[1:])]
 h=[F(K,N*(m+1)*comb(m,r))-F(c if r==0 else 0,2) for r in range(m+1)];q=[t-y for t,y in zip(h,b)]
 def cn(a,j):return int(j==0)if a==0 else (-1)**j*comb(a+j-1,j)
 cols=[];co=[]
 for d in reversed(range(1,m+1,2)):
  a=(m-d+1)//2 if m%2==0 else (m-d)//2
  v=[cn(a,d-j)+(cn(a+1,d-j)if m%2 else 0) for j in range(d+1)]
  z=q[d]/v[d];l=round(z)
  for j,u in enumerate(v):q[j]-=z*u;b[j]+=l*u
  cols.append(v);co.append(l)
 assert not any(q)
 mul=[c+2*b[0]+(m*b[1]if m else 0)]+b[2:]
 def audit(x):
  return [x[0]+sum(w*((comb(s,j)if s>=j else 0)+(comb(m-s,j)if m-s>=j else 0)) for j,w in enumerate(x[1:],2))for s in range(m+1)]==D
 assert audit(mul)
 return K,mul,cols,co
if __name__=='__main__':
 from fib_sym_safety import audit
 bad=audit(65538)
 for N in bad:
  K,v,C,l=lift(N);print(N,K.bit_length(),min(v),flush=True)
