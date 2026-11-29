"""Create exact integral necessary active-cone inequalities for the full S11 noncut period recursion.
Optional SciPy only suggests rows: all emitted inequalities remain mathematical truths checked by dot products."""
from eleven_mixed_min import parts,profile,Y
from scipy.optimize import linprog
from scipy.spatial import ConvexHull
from sympy import Matrix
from functools import cache
from math import gcd,lcm
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import numpy as np,sys,warnings,json
warnings.filterwarnings('ignore')
def matrix():
 B=[b for b in parts(9)if max(b)>1];A={b:profile(b)[1]for b in B};base=[(5,4),(4,4,1),(4,3,1,1),(3,3,3),(2,1,1,1,1,1,1,1)]
 x=np.array([A[b]for b in B]).T
 def weight(b):
  e=np.zeros(len(B));e[B.index(b)]=-1;v=linprog(e,A_eq=x,b_eq=Y,options=dict(threads=1)).fun;return -v
 order=sorted(set(B)-set(base),key=lambda b:(weight(b),b))+base
 return order,np.array([A[b]for b in order],dtype='int64')
def solve():
 order,A=matrix();m=len(A);F=[]
 @cache
 def det(ms):return round(np.linalg.det(np.array(ms,float)))
 for i in range(m-5+1):
  V=A[i:];co=V/V.sum(axis=1)[:,None];pts=np.delete(co,4,axis=1);ch=ConvexHull(pts);W=set()
  for ss in ch.simplices:
   p=V[ss];r=[]
   for j in range(5):
    B=np.delete(p,j,axis=1)
    # exact integer 4x4 determinant via balanced bareiss or sympy
    d=int(Matrix(B.tolist()).det(method='domain-ge'));r.append((-1)**j*d)
   t=np.array(r,dtype='int64');u=V@t
   if max(u)<=0:t=-t;u=-u
   if min(u)<0 or max(u)==0:continue
   z=gcd(*map(int,t));W.add(tuple(int(h)//z for h in t))
  # Even if hull suggests a subset only, extra search cannot suppress an actual solution.
  F.append(sorted(W));assert all(all(sum(x*y for x,y in zip(v,r))>=0 for v in V)for r in W)
 M=Matrix(A[-5:].T.tolist()).inv();ds=lcm(*(int(x.q)for x in M));inv=[[int(M[i,j]*ds)for j in range(5)]for i in range(5)]
 return dict(order=order,columns=A.tolist(),facets=F,den=ds,inv=inv,Y=Y)
if __name__=='__main__':
 o=solve();f=Path(__file__).parent/'certificate_examples/ten_cutless_fan.json';f.write_text(json.dumps(o,separators=(',',':'))+'\n')
 with open('/tmp/ten_cutless_fan.txt','w')as v:
  print(len(o['columns']),*o['Y'],file=v)
  for row in o['columns']:print(*row,file=v)
  for Q in o['facets']:
   print(len(Q),file=v)
   for q in Q:print(*q,file=v)
  print(o['den'],file=v)
  for row in o['inv']:print(*row,file=v)
 print('fan',len(o['columns']),list(map(len,o['facets'])),f.stat().st_size,flush=True)
