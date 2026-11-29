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
 K=list(V);D=[comb(b,j)for j in range(1,b)];A=np.asarray([[k[j]/D[j] for j in range(b-1)]for k in K]).T;res=linprog([-k[-1]for k in K],A_eq=A,b_eq=np.ones(b-1),bounds=(0,None));assert res.success
 fr=lambda x:F(float(x)).limit_denominator(10**7);u=[fr(-e)/d for e,d in zip(res.eqlin.marginals,D)];assert all(sum(v*y for v,y in zip(k,u))>=k[-1]for k in K)
 ix=[i for i,w in enumerate(res.x)if w>1e-8];w0=sy.linsolve((sy.Matrix([K[i][:-1]for i in ix]).T,sy.Matrix(D)));w0=list(w0)[0];assert all(x.is_Rational and x>=0 for x in w0);values=sum(w*K[i][-1]for i,w in zip(ix,w0));assert sum(v*y for v,y in zip(D,u))==values
 print('b',b,'R',rmax,'max',values,'dual',list(map(str,u)),flush=True)
 doc=dict(b=b,r=rmax,t=str(values),dual=list(map(str,u)),primal=[[V[K[i]][0],V[K[i]][1],str(w)]for i,w in zip(ix,w0)if w]);return doc
if __name__=='__main__':
 v={}
 for b in range(int(sys.argv[1]),int(sys.argv[2])+1):v[str(b)]=one(b,int(sys.argv[3]))
 (p/f'sparse-bound-{sys.argv[1]}-{sys.argv[2]}-r{sys.argv[3]}.json').write_text(json.dumps(v,separators=(',',':'))+'\n')
