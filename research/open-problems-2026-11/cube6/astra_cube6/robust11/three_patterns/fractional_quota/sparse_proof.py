"""Numerics suggest tight supports only; outputs fully rational primal and dual or nothing."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
import sys,json,numpy as np,sympy as sy
from scipy.optimize import linprog
p=Path(__file__).resolve().parent
def parts(r,c,lo=1):
 if not r:yield ();return
 for i in range(lo,c//r+1):
  for z in parts(r-1,c-i,i):yield (i,)+z
def signatures(b,rmax):
 V={}
 for r in range(rmax+1):
  for hs in parts(r,b-1-r):
   m=2+sum(hs);z=b+1-m-r;c=tuple([-v for v in hs]+[0]*z+[1]*m)
   for mark in sorted(set(c)):
    a=list(c);a.remove(mark);n1=a.count(1);z0=a.count(0);neg=[u for u in a if u<0];g={(0,1):1}
    for u in neg:
     h=g.copy()
     for (l,d),k in g.items():h[l+1,d-u]=h.get((l+1,d-u),0)+k
     g=h
    col=[0]*(b+1)
    for (l,d),co in g.items():
     if d>n1:continue
     for j in range(z0+1):col[l+d+j]+=co*comb(n1,d)*comb(z0,j)
    V.setdefault(tuple(col[1:]),(mark,tuple(a)))
 return V
def one(b,rmax):
 V=signatures(b,rmax);K=list(V);D=[comb(b,j)for j in range(1,b)];A=np.asarray([[k[j]/D[j] for j in range(b-1)]for k in K]).T;res=linprog([-k[-1]for k in K],A_eq=A,b_eq=np.ones(b-1),bounds=(0,None),method='highs-ds');assert res.success
 ix=[i for i,w in enumerate(res.x) if w>1e-9];C=sy.Matrix([K[i][:-1]for i in ix]).T
 w=next(iter(sy.linsolve((C,sy.Matrix(D)))));assert all(x.is_Rational and x>=0 for x in w) and list(C*sy.Matrix(w))==D
 t=sum(ww*K[i][-1]for i,ww in zip(ix,w))
 # Get exact adjusted dual over its active face. Greedily complete an independent basis by the closest-to-tight rows.
 fl=-res.eqlin.marginals;eps=np.asarray(A.T@fl-[k[-1]for k in K]);cand=list(dict.fromkeys(ix+list(map(int,np.argsort(abs(eps))[:max(7*len(D),len(ix))]))))
 S=sy.Matrix([K[i][:-1]for i in cand]);cols=list(S.T.rref()[1]);bas=[cand[i]for i in cols];B=sy.Matrix([K[i][:-1]for i in bas]);tar=sy.Matrix([K[i][-1]for i in bas]);assert len(bas)==b-1
 u=B.inv()*tar;assert sum(a*v for a,v in zip(u,D))==t and all(sum(v*a for v,a in zip(k,u))>=k[-1]for k in K)
 out=dict(b=b,r=rmax,t=str(t),columns=len(K),dual=list(map(str,u)),primal=[[V[K[i]][0],list(V[K[i]][1]),str(ww)]for i,ww in zip(ix,w)if ww])
 fn=p/f'sparse-sharp-b{b}-r{rmax}.json';fn.write_text(json.dumps(out,separators=(',',':'))+'\n');print(b,rmax,len(K),len(ix),t,'margin_from_2',t-2,'≈',float(t),flush=True)
if __name__=='__main__':
 for a in sys.argv[1:]:
  b,r=map(int,a.split(':'));one(b,r)
