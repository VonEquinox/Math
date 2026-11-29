#!/usr/bin/env python3
"""No solver or construction module is imported; exact Fraction arithmetic and all real cube vertices."""
from fractions import Fraction as F
from math import gcd, comb
from itertools import combinations
from pathlib import Path
import json
root=Path(__file__).parent

def native_proof(J):
 n,k=J["n"],J["k"]; normal=[(a["normal"],a["mult"])for a in J["planes"]]
 assert len({tuple(c)for c,h in normal})==len(normal)
 assert all(len(c)==n and all(type(x)is int for x in c)and type(h)is int and h>0 for c,h in normal)
 assert all(sum(x<0 for x in c)<=1 and max(c)<=1 and sum(c)>=1 for c,h in normal)
 costs=[sum(h for c,h in normal if c[i])for i in range(n)]
 assert costs[0]==k and min(costs[1:])>k
 cov={}
 for j in range(1,n+1):
  for S in combinations(range(n),j):
   cov[sum(1<<i for i in S)]=sum(h for c,h in normal if sum(c[i]for i in S)==1)
 size=sum(h for c,h in normal)
 H=sum(F(1,i)for i in range(1,n+1))
 extra={S:z-k for S,z in cov.items() if z!=k}
 assert min(cov.values())==k and all(len(S)in (1,2) and cov[sum(1<<i for i in S)]==k for j in (1,2) for S in combinations(range(n),j))
 assert list(extra)==[J["excess_mask"]];E=J["excess_mask"];q=E.bit_count()*comb(n,E.bit_count())
 assert q%J["G"]==0 and extra[E]==q//J["G"] and size==J["size"]==k*H+F(1,J["G"])
 print("n=%s k=%s m=%s vertices=%s excess=%s costs=%s"%(n,k,size,len(cov),extra,costs))
def test_combinatorial(n):
 atoms=list(range(n))
 for h in range(1,n+1):
  for U in combinations(atoms,h):
   A=set(U)
   for t in range(2,h):
    for r in range(n+1):
     for S in combinations(atoms,r):
      x=len(A.intersection(S))
      lhs=sum((x-t*(i in S)==1)for i in A)
      rhs=(h-1)*(x==1)+(t+1)*(x==t+1)
      assert lhs==rhs
    for j in range(t+1,h+1):assert (t+1)*comb(j,t+1)==j*comb(j-1,t)
def arith():
 predefined=[4,5,6,7,8,7,8,8,8,9,10,11,12,13,16,16,16,13,14,15,16,15,16,16,16,17,18,23,24,23,24]
 H=F(0)
 for n in range(1,601):
  H+=F(1,n)
  if n<7:continue
  if n<=37:s=predefined[n-7]
  else:
   t=1<<(n.bit_length()-2);s=t if n<3*t else 2*t
   assert n<=3*s<=2*n
  d=H.denominator;Q=s*comb(n,s);G=gcd(d,Q)
  assert G>n*(n-1) and (G&-G)==d&-d
  k=(-pow(H.numerator,-1,d)*(d//G))%d
  assert k%2==1 and (k*H+F(1,G)).denominator==1
 print("native subset identities n=2..8; prime/layer criterion and odd classes n=7..600: PASS")
if __name__=='__main__':
 for n in range(2,9):test_combinatorial(n)
 arith()
 for s in sorted((root/'certificate_examples').glob('one_tight_raw_n*.json')):native_proof(json.loads(s.read_text()))
