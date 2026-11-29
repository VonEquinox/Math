"""Scalar raw subset-frequency comparisons plus genuinely rank-two target equations. No trees or ladder tests."""
from functools import lru_cache
from math import comb,factorial,gcd
from collections import Counter
from itertools import combinations_with_replacement
from random import Random
import sys
@lru_cache(None)
def pparts(P,k,lo=1):
 if P<k*lo or k<=0:return ()
 if k==1:return ((P,),)
 return tuple((a,)+B for a in range(lo,P//k+1)for B in pparts(P-a,k-1,a))
def table(v):
 d=Counter({(0,0):1})
 for x,c in Counter(v).items():
  z=Counter()
  for (a,k),s in d.items():
   for j in range(c+1):z[a+x*j,k+j]+=s*comb(c,j)
  d=z
 return d
def scalar(v,h,F):
 N=len(v);den=factorial(N)
 sizes=[(k,F[h,k])for k in range(1,N+1)if F[h,k]]
 if not sizes:return None
 d=sizes[0][0];T=sum(v)
 obs=d*sum(factorial(k-1)*factorial(N-k)*w for k,w in sizes)==den
 I=(d==N and T==h)
 II=(T>=h and all(x*d==h if x>0 else (x*d)%h==0 for x in v))
 III=(T==h and all(x in (-h,d*h)for x in v))
 assert obs==(I or II or III),(v,h,d,obs,I,II,III)
 return int(obs),d
def bridge(Nmax):
 ncnt=eq=raw=0;hist=Counter()
 for n in range(1,Nmax+1):
  for p in range(1,n):
   q=n-p
   for P in range(max(p,q+1),n):
    for a in pparts(P,p):
     for Q in range(q,P):
      for b in pparts(Q,q):
       v=a+tuple(-x for x in b)
       if gcd(*v)!=1:continue
       ncnt+=1;f=table(v);o,d=scalar(v,P-Q,f);eq+=o
       if o and d<n:hist[d]+=1
  print('primitive necessary-range bridges through',n,'lists',ncnt,'equality',eq,'proper-hit equality by sparsity',dict(sorted(hist.items())),flush=True)
def small():
 ncnt=eq=0
 for n in range(1,9):
  for v in combinations_with_replacement((-4,-3,-1,1,2,3,4),n):
   if gcd(*v)!=1:continue
   f=table(v)
   for h in range(1,sum(x for x in v if x>0)+1):
    t=scalar(v,h,f)
    if t:ncnt+=1;eq+=t[0]
  print('all targets mixed signs through',n,ncnt,'hit tables',eq,'equalities PASS',flush=True)
def vec():
 r=Random(6263001);q=eq=0
 for n in range(2,13):
  for a in range(300):
   v=tuple(r.choice(((1,0),(0,1),(1,-1),(-1,1),(-1,0),(2,1),(0,-1)))for _ in range(n))
   if all(x*v[0][1]==y*v[0][0]for x,y in v):continue
   Z=[(0,0)]
   for x,y in v:Z += [(x+a,y+b)for a,b in Z]
   for H in {Z[-1],r.choice(Z),(1,0)}-{(0,0)}:
    true=[m.bit_count()for m,z in enumerate(Z)if z==H]
    if not true:continue
    c=Counter(true);d=min(c);o=d*sum(factorial(k-1)*factorial(n-k)*a for k,a in c.items())==factorial(n)
    assert o==(d==n and H==Z[-1]);q+=1;eq+=o
  print('true simultaneous rank2 through',n,q,'hit tables',eq,'equalities PASS',flush=True)
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='bridges':bridge(int(sys.argv[2]))
 else:small();vec()
