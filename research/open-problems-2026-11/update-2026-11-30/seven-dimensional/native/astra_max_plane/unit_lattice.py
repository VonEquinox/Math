"""Exact full weight-one column lattice: coordinate presentation from multivariate binomial differences.
Characteristic-p nullity checks have Boolean 2^n, not binom(2n-1,n), columns."""
from math import comb,lcm
from itertools import combinations
from functools import lru_cache
from time import monotonic
def rows(n,p):
 def invL(U,s):
  mask=(1<<n)-1^U;rem=[1<<i for i in range(n)if mask>>i&1]
  return [U+sum(z)for z in combinations(rem,s-U.bit_count())]
 yield {1<<i:1 for i in range(n)}
 for t in range(n-1,0,-1):
  for T in combinations([1<<i for i in range(n)],t):
   U=sum(T)
   for s in range(t+1,n+1):
    v={i:1 for i in invL(U,s)}
    b=(-comb(s-1,t-1))%p
    if b:v[U]=b
    yield v
def dim(n,p):
 base={};D=(1<<n)-1
 if p==2:
  for d in rows(n,2):
   x=sum(1<<i for i in d)
   while x:
    lead=x.bit_length()-1
    if lead in base:x^=base[lead]
    else:base[lead]=x;break
 else:
  for v in rows(n,p):
   while v:
    t=max(v)
    if t not in base:base[t]={i:a*pow(v[t],-1,p)%p for i,a in v.items()};break
    f=v[t]
    for i,c in base[t].items():
     a=(v.get(i,0)-f*c)%p
     if a:v[i]=a
     else:v.pop(i,None)
 return D-len(base)
if __name__=='__main__':
 import sys
 for n in range(2,(int(sys.argv[1])if len(sys.argv)>1 else 10)+1):
  st=monotonic();print(n,[(p,dim(n,p))for p in [2,3,5,7,11]if p<=n],round(monotonic()-st,2),flush=True)
