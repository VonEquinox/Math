"""The simultaneous two-equal-low-pairs / equal-high-pair-sums obstruction.
Python standard library only. Run with the original 4D and 5D true-trace tables."""
from fractions import Fraction as F
from functools import cache,reduce
from operator import xor
from itertools import product,combinations
from math import lcm
from collections import Counter
import sys
@cache
def parities(n,mask):
 p=n+1;pts=([x for x in range(1,32)if x.bit_count()<=2] if n==4 else range(1,32))
 A=[[F((x>>i)&1)for i in range(p)]+[F(1)]for j,x in enumerate(pts)if mask>>j&1]+[[F(1)]*p+[F(2)]]
 rank=0;pv=[]
 for i in range(p):
  j=next((j for j in range(rank,len(A))if A[j][i]),None)
  if j is None:continue
  A[rank],A[j]=A[j],A[rank];A[rank]=[a/A[rank][i]for a in A[rank]]
  for j,r in enumerate(A):
   if j!=rank and r[i]:A[j]=[a-r[i]*b for a,b in zip(r,A[rank])]
  rank+=1;pv.append(i)
 assert all(not any(r) for r in A[rank:])
 free=[i for i in range(p)if i not in pv];L=lcm(*(x.denominator for r in A[:rank]for x in r))
 ans=set()
 for c in product(range(2*L),repeat=len(free)):
  a=[0]*p
  for j,x in zip(free,c):a[j]=x
  for i,r in zip(pv,A):
   b=r[-1]-sum(r[j]*x for j,x in zip(free,c))
   if b.denominator!=1:break
   a[i]=int(b)
  else:ans.add(sum((v&1)<<i for i,v in enumerate(a)))
 return ans
def partitions(R,g):
 assert len(R)==9
 s=reduce(xor,R,0);strong=weak=False
 for i,a in enumerate(R):
  if s!=a:continue
  pairs=[(j,k)for j,k in combinations(range(9),2)if i not in (j,k)and R[j]^R[k]==(g^a)]
  for p,q in combinations(pairs,2):
   U=set(p+q)
   if len(U)!=4:continue
   T=[R[j]for j in range(9)if j!=i and j not in U];weak=True
   if all(m%2==0 for m in Counter(T).values()):strong=True
 return weak,strong
def census(n,fn):
 tot=Counter();weak=strong=Counter();weak=Counter()
 for line in open(fn):
  _,_,*M=map(int,line.split())
  for a in product(*(parities(n,m)for m in M)):
   if n==4:jobs=[(0,a)]
   else:jobs=[(g,a[:j]+a[j+1:])for j,g in enumerate(a)if g]
   for g,R in jobs:
    k=g.bit_count();tot[k]+=1;a0,a1=partitions(R,g)
    if a0:weak[k]+=1
    if a1:strong[k]+=1
 print(n,'configurations',dict(tot),'through equal high sums',dict(weak),'through both conditions',dict(strong))
 assert tot==({0:35}if n==4 else {2:204,4:50,6:26}) and not strong
census(4,sys.argv[1]);census(5,sys.argv[2])
