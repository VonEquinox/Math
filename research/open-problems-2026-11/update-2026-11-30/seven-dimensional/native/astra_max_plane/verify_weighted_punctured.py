#!/usr/bin/env python3
"""Exact direct rank (sympy for small parameters), actual native eleven traces plus costs."""
from itertools import combinations,product
from fractions import Fraction as F
from math import comb,ceil
from collections import deque
from sympy import Matrix, ZZ
from sympy.polys.matrices import DomainMatrix as DM
from pathlib import Path
import sys,json

def optical(a,b):
 T=max(F(4*a+b,3),F(6*a+3*b,5),F(2*a+3*b,3));H=max(F(4*a,3)+F(b,2),F(2*a+3*b,3))
 hole=(a>=1 and (a-1)%3==0 and 4*((a-1)//3)+1==b)
 return ceil(T),ceil(T)+int(hole),ceil(H)+int(hole)

def mono(deg,q):
 if q==1:yield(deg,);return
 for j in range(deg+1):
  for a in mono(deg-j,q-1):yield(j,)+a

def algebra(a,b,D):
 if D<0:return False,False
 X=[u for u in mono(D,4) if max(u)<=D-a];rows=[]
 if not X:return False,False
 signed=[(-1,1,1),(1,-1,1),(1,1,-1)]
 for pt in signed:
  for s in range(b):
   for t in mono(s,3):
    row=[]
    for u in X:
     x=1
     for j in range(3):
      if u[j]<t[j]:x=0;break
      x*=comb(u[j],t[j])*pt[j]**(u[j]-t[j])
     row.append(x)
    rows.append(row)
 o=[(-1)**sum(u[:3])for u in X]
 if not rows:return True,True
 A=DM.from_list(rows,ZZ).to_sparse();M=DM.from_list(rows+[o],ZZ).to_sparse()
 rank=A.rank();return rank<len(X),M.rank()>rank

def check_alg(mx):
 for a in range(mx+1):
  for b in range(mx+1):
   u,p,h=optical(a,b)
   for D in {u-1,u,p}:
    x,y=algebra(a,b,D);assert (x,y)==(D>=u,D>=p),(a,b,D,u,p,x,y)
 print('all non-symmetrized native four-homogeneous-coordinate Hasse matrices exact over QQ PASS through a,b=',mx,flush=True)

def forms():
 odds=[1,2,4,7]; ev=[3,5,6];rows=[]
 for s in odds+ev:
  x=tuple(s>>i&1 for i in range(3));z4=F(sum(x)-1,2);z=tuple(v-z4 for v in x)+(z4,);rows.append((x,z))
 C=[[int(z[i]==0)for x,z in rows]for i in range(4)]
 Hraw=[[int(x[i]==1)for x,z in rows]for i in range(3)]+[[int(x[i]+x[j]==1)for x,z in rows]for i,j in combinations(range(3),2)]
 for i,j in combinations(range(4),2):C.append(next(z for z in Hraw if z[i] and z[j]))
 C.append([int(sum(z[:3])==z[3]) for x,z in rows]);return C

def verify_h(N):
 C=forms()
 ex=N
 # Exact two-layer count via every distribution of H color total and odd degrees.
 # Small BFS already tests genuine nonuniform incidence near both chamber borders.
 seen={(0,)*7:0};q=deque([(0,)*7]);want={(a,b) for a in range(N+1) for b in range(N+1)}
 found={}
 while q:
  x=q.popleft();k=seen[x];a=min(x[:4]);b=min(x[4:])
  for i,j in list(want):
   if i<=a and j<=b:
    found[i,j]=k;want.remove((i,j))
  if not want:break
  for w in C:
   y=tuple(min(N,u+v) for u,v in zip(x,w))
   if y not in seen:seen[y]=k+1;q.append(y)
 assert all(c==optical(a,b)[2]for (a,b),c in found.items())
 print('native 11-plane BFS PASS 0<=a,b<=',N,'visited',len(seen),'states',flush=True)
 
def cert():
 data=json.loads((Path(__file__).parent/'certificate_examples/upper_first_n7_d2_k70.json').read_text())
 P=data['planes'];n=data['n'];d=data['d'];k=data['k']
 for v in range(1<<n):
  s=sum(p['multiplicity'] for p in P if sum(c for i,c in enumerate(p['c']) if v>>i&1)==p['b'])
  assert s==(k if v.bit_count()>=d else 0)
 assert sum(p['multiplicity']for p in P)==223;print('protected d=2 uniform n7 k70/223 separately verified all 128 vertices.')
if __name__=='__main__':cert();check_alg(int(sys.argv[1]) if len(sys.argv)>1 else 4);verify_h(int(sys.argv[2])if len(sys.argv)>2 else 4)
