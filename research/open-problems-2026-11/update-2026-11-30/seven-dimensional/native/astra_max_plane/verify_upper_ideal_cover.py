#!/usr/bin/env python3
"""Exact native primal/dual/smith checks for U_{n,d}; uses Fraction and sympy, never a floating LP."""
from fractions import Fraction as F
from itertools import combinations
from math import comb,gcd,lcm,prod
from sympy import Matrix,ZZ
from sympy.matrices.normalforms import smith_normal_form
import argparse

def verify(N):
 for n in range(1,N+1):
  for d in range(1,n+1):
   U=[s for s in range(1<<n) if s.bit_count()>=d]
   B=lambda s,t:(s&t).bit_count()==d
   y={s:F(d,s.bit_count()*comb(n,s.bit_count())) for s in U}
   assert all(sum(y[t] for t in U if B(s,t))==1 for s in U)
   assert all(not B(s,t) for s in range(1<<n) if s not in y for t in U)
   assert sum(y.values())==d*sum(F(1,s) for s in range(d,n+1))
   if n<=5:
    BM=Matrix([[int(B(s,t)) for t in U] for s in U]); inv=BM.inv(); assert all(inv[i,j]==(-1)**((s&t).bit_count()+d)*F(d,n*comb(n-1,(s|t).bit_count()-d)) for i,s in enumerate(U) for j,t in enumerate(U)); assert abs(BM.det(method='domain-ge'))==prod(comb(s.bit_count(),d) for s in U)
   if n<4 or d!=n-2: continue
   full=(1<<n)-1
   def col(c,b):
    hits=[s for s in range(1<<n) if sum(c[i] for i in range(n) if (full^s)>>i&1)==b]
    assert hits and set(hits)<=set(U)
    return tuple(int(s in hits) for s in U)
   def w(c):return sum(y[s]*v for s,v in zip(U,c))
   Q=n*(n-1)
   mcols=[tuple(int(B(s,t)) for s in U) for t in U]
   aux=[col([1 if i!=z else -1 for i in range(n)],0) for z in range(n)]
   assert all(w(c)==1 for c in mcols+aux)
   for I in range(1<<n):
    i=I.bit_count(); c=col([2 if I>>j&1 else 1 for j in range(n)],2)
    assert Q*(1-w(c))==i*(n+1-i)
   if n<=10:
    A=Matrix(mcols+aux).T; smith=smith_normal_form(A,domain=ZZ)
    ds=[abs(int(smith[i,i])) for i in range(len(U))]
    assert prod(ds)==Q//gcd(n,2)
    assert [u for u in ds if u>1]==[Q//gcd(n,2)]
   gens={2,n-2,(n-2)*(n-1)}|{i*(n+1-i) for i in range(n+1)}
   reach={0}
   for j in range(1,3*Q+1):
    if any(j-i in reach for i in gens if i>0):reach.add(j)
   for k in range(1,3*Q+1):
    r=((3*n-2)*k)%Q
    bad=(n%2==1 and 0<r<n-2 and r%2==1)
    assert (r not in reach)==bad and r+Q in reach
  print("all native primal/dual, basis determinants up to n=5, codim2 SNF and residue semigroup checks PASS n=",n,flush=True)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',type=int,default=8);a=p.parse_args();verify(a.n)
