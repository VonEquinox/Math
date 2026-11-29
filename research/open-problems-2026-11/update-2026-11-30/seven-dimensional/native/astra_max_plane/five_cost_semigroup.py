"""31-dimensional exposed-face lattice for five-dimensional true-cut cost; exact weighted quotient Dijkstra and positive normal form. Native rational/integer vectors; no optimization solver relied on for the theorem."""
from pathlib import Path
from fractions import Fraction
from itertools import permutations
from heapq import heappop,heappush
from math import lcm
from collections import Counter
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
import numpy as np,json,sys
from five7_cut_frontier import gen
P=Path(__file__).parent
def solve(callback=None):
 A,C,H=gen();w=np.array([[3,2,3][min(i.bit_count(),6-i.bit_count())-1]for i in range(1,32)]);D=10*(3+C)-A@w;X=Matrix(A[D==0].T.tolist());M=hermite_normal_form(X);assert M.shape==(31,31)and abs(M.det())==320;Bi=M.inv();Q=lcm(*(int(a.q)for a in Bi));B=np.array((Q*Bi).tolist(),dtype=np.int64);B=B[np.any(B%Q,axis=1)]%Q
 def tail(v):return tuple((B@v%Q).tolist())
 X0=np.array([[i>>j&1 for i in range(1,32)]for j in range(5)],dtype=int);ch=np.array([(-1)**i.bit_count()for i in range(1,32)])
 def cls(v):return (int(ch@v%10),*((X0@v%2).tolist()))
 assert len({cls(row)for row in A[D==0]})==1 and cls(A[D==0][0])==(0,)*6
 add=lambda a,b:tuple((u+v)%(10 if i==0 else 2)for i,(u,v)in enumerate(zip(a,b))); O=cls(np.zeros(31,dtype=int));S={}
 for j,row in enumerate(np.eye(31,dtype=int)):a=cls(row);S[a]=min(S.get(a,(100,)),(int(w[j]),j+1))
 for j,row in enumerate(A):
  if D[j]:a=cls(-row);S[a]=min(S.get(a,(100,)),(int(D[j]),-(j+1)))
 assert all(c>0 for c,i in S.values());V={O:0};path={O:[]};h=[(0,O)]
 while h:
  d,v=heappop(h)
  if d!=V[v]:continue
  for g,(b,j)in S.items():
   k=add(v,g);c=d+b
   if c<V.get(k,10**6):V[k]=c;path[k]=path[v]+[j];heappush(h,(c,k))
 assert len(V)==320;G=[];print('active classes',X.shape,'index',len(V),'exponent',Q,'weight types',len(S),'diameter',max(V.values()));
 for k in range(10):
  g=cls(-k*np.ones(31,dtype=int));z=V[g];assert(78*k+z)%10==0;G.append(z);
  if callback is not None:callback(k,z,path[g],A,C,H,D,w)
  print(k,z,(78*k+z)//10,path[g])
 return G
if __name__=='__main__':solve()
