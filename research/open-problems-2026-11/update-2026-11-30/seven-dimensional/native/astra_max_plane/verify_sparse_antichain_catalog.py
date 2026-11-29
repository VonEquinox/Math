"""Independent finite search over all full-rank exceptional passports for r<=4, arbitrary signs."""
from collections import defaultdict
from itertools import combinations,product
from functools import lru_cache
from fractions import Fraction as Q
from math import comb
def inv(matrix):
 r=len(matrix);a=[[Q(z>>i&1) for i in range(r)]+[Q(i==j)for i in range(r)]for j,z in enumerate(matrix)]
 for i in range(r):
  j=next((j for j in range(i,r)if a[j][i]),None)
  if j is None:return None
  a[i],a[j]=a[j],a[i];d=a[i][i];a[i]=[x/d for x in a[i]]
  for j in range(r):
   if j!=i and a[j][i]: d=a[j][i];a[j]=[x-d*y for x,y in zip(a[j],a[i])]
 return [row[r:] for row in a]
def rank(rows,r):
 piv={}
 for v in rows:
  x=[Q(v>>i&1)for i in range(r)]
  for i,p in sorted(piv.items()):
   if x[i]:
    f=x[i];x=[a-f*b for a,b in zip(x,p)]
  i=next((i for i,y in enumerate(x)if y),None)
  if i is not None:
   z=x[i];piv[i]=[y/z for y in x]
 return len(piv)
def profile(b,d):
 r=len(b);S=[Q(0)]
 for x in b:S+=[v+x for v in S]
 if any(x.denominator==1 and x<=0 for x in S[1:]):return
 H={i:int(s)for i,s in enumerate(S)if s.denominator==1 and 1<=s<=d}
 if any(s>i.bit_count()for i,s in H.items()):return
 if any(y!=x and y&x==y and H[y]>=H[x]for x in H for y in H):return
 if rank(H,r)<r:return
 return tuple(sorted((j.bit_count(),s)for j,s in H.items()))
def wt(p,r,d,n):
 W=Q(comb(n-r,d),d*comb(n,d))
 for j,s in p:W+=Q(comb(n-r,d-s),(d-s+j)*comb(n,d-s+j))
 return W
def catalog(d,r):
 found=set(); end=1<<r
 # All valid non-singleton rows correspond to s in 1..min(d,|J|).
 for M in combinations((j for j in range(1,end)if j.bit_count()>=2),r):
  T=inv(M)
  if not T:continue
  for u in product(*[range(1,min(d,j.bit_count())+1)for j in M]):
   b=tuple(sorted(sum(t*s for t,s in zip(row,u))for row in T))
   if 1 not in b:found.add(b)
 return {b:p for b in found if (p:=profile(b,d))is not None}
if __name__=='__main__':
 for d in range(1,5):
  for r in range(1,5):
   X=catalog(d,r);n=10000+d*100
   if r<=2:assert not X
   if r>=3:
    W={b:wt(p,r,d,n)for b,p in X.items()};best=max(W.values())
    assert [b for b,y in W.items()if y==best]==[(Q(1,2),)*r]
    for nn in range(d*(r-1),d*(r-1)+12):
     if nn-r<d or nn<=r:continue
     w2={b:wt(p,r,d,nn)for b,p in X.items()}
     assert w2[(Q(1,2),)*r]==max(w2.values())
     if nn>d*(r-1) or r>=4:assert sum(z==max(w2.values())for z in w2.values())==1
    if r==3:
     assert len(W)==(1 if d==1 else 2)
     if d>=2:assert max(W.values())-min(W.values())==Q(2*(n-2*d),n*(n-1)*(n-2))
   print('minimum d',d,'exception count',r,'full-rank antichain orbits',len(X),'PASS',flush=True)
