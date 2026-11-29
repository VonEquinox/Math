"""Nine actual projective source directions, no source lies on two distinct rich projective lines. Enumerate the only possible short-circuit patterns at the true threshold ten. In a half-turn order a<b<c, the only positive triple sign patterns are +-+ and -+-. No cross-plane projective consistency imposed, a valid conservative relaxation."""
from itertools import combinations,product
from functools import lru_cache
from math import comb
from collections import Counter
def partitions(n,r=6):
 if not n:yield ()
 for k in [6,5,4,3,1]:
  if k<=r and k<=n:
   for t in partitions(n-k,k):yield(k,)+t
def splits(n,k):
 if not k:
  if n==0:yield []
  return
 for m in range(1,n-k+2):
  for t in splits(n-m,k-1):
   for a in range(m+1):yield [(a,m-a)]+t
@lru_cache(None)
def local(k,s):
 out=set()
 for m in splits(s,k):
  pair=sum(a*b for a,b in m);tri=sum(m[i][0]*m[j][1]*m[l][0]+m[i][1]*m[j][0]*m[l][1]for i,j,l in combinations(range(k),3))
  tp=tuple(sorted((min(a,b),max(a,b))for a,b in m if a+b>1));out.add((pair,tri,tp))
 return sorted(out)
def go():
 Z=set();marks=Counter()
 for P in partitions(9):
  if sum(comb(k,3)for k in P)<6:continue
  for z in range(3):
   for S in product(*(range(k,min(6-z,k+2-z)+1)for k in P)):
    if sum(S)!=11-z:continue
    for L in product(*(local(k,s)for k,s in zip(P,S))):
     h=z+sum(a+b for a,b,t in L)
     if h<10:continue
     ss=tuple(sorted((k,s,a,b,t)for k,s,(a,b,t)in zip(P,S,L)));Z.add((z,ss,h));marks[(P,z,h)]+=1
 print('upper all rich-disjoint nine-direction partitions',sorted(marks.items()),'stratified slot descriptions',len(Z),flush=True)
 for a in sorted(Z):print(a,flush=True)
 return Z
if __name__=='__main__':go()
