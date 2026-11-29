"""Endpoint of singleton quota 2 in dimension b / pair quota 2 after splitting. Limited to at most R negative augmented coefficients. Every proposed feasible optimum is reconstructed exactly (positive construction independent of the numerical solver)."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
from itertools import combinations_with_replacement
import sys,json,numpy as np,sympy as sy
from scipy.optimize import linprog
p=Path(__file__).resolve().parent
def one(b,rmax):
 T=set();V={}
 for r in range(rmax+1):
  for hs in combinations_with_replacement(range(1,b),r):
   m=2+sum(hs);z=b+1-m-r
   if z<0:continue
   c=tuple([-v for v in hs]+[0]*z+[1]*m)
   for mark in set(c):
    a=list(c);a.remove(mark);g={0:1};ne=[u for u in a if u<0];one=a.count(1);ze=a.count(0);d=[0]*(b+1)
    for s in range(1<<len(ne)):
     ii=s.bit_count();k=1-sum(ne[j]for j in range(len(ne))if s>>j&1)
     if k>one:continue
     for j in range(ze+1):d[ii+k+j]+=comb(one,k)*comb(ze,j)
    R=tuple(d[1:]);V.setdefault(R,(mark,tuple(a)))
 K=list(V);D=[comb(b,j)*(1+int(j==b))for j in range(1,b+1)];Z=np.asarray([[a/v for a,v in zip(k,D)]for k in K],dtype=float).T;res=linprog(np.ones(len(K)),A_eq=Z,b_eq=np.ones(b),bounds=(0,None),method='highs')
 if not res.success:print('NO NUMERICAL',b,rmax,res.message[:40],flush=True);return
 idx=[i for i,v in enumerate(res.x)if v>1e-8];M=sy.Matrix([K[i]for i in idx]).T;sx=sy.linsolve((M,sy.Matrix(D)));ss=list(sx)[0];assert all(x.is_Rational and x>=0 for x in ss);weights=[F(int(x.p),int(x.q))for x in ss];assert sum(weights)==sum(F(1,j)for j in range(1,b+1))+F(1,b);assert all(sum(K[i][j]*w for i,w in zip(idx,weights))==dd for j,dd in enumerate(D))
 o={'n':b,'negative_limit':rmax,'total':str(sum(weights)),'primal':[[V[K[i]][0],V[K[i]][1],str(w)]for i,w in zip(idx,weights)if w]};print('YES exact',b,rmax,len(K),len(idx),flush=True);return o
if __name__=='__main__':
 es={}
 for b in range(int(sys.argv[1]),int(sys.argv[2])+1):
  z=one(b,int(sys.argv[3]))
  if z:es[str(b)]=z
 (p/f'single2-sparse-{sys.argv[1]}-{sys.argv[2]}-r{sys.argv[3]}.json').write_text(json.dumps(es,separators=(',',':'))+'\n')
