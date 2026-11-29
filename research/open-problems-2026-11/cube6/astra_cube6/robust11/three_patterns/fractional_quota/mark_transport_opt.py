"""Restricted to the complete unit-weight hyperplane dictionary; signed pulse l1, solver proposal, rigorous matching rational certificates."""
from pathlib import Path
from math import comb
from collections import Counter
from fractions import Fraction as F
import sys,json
import numpy as np,sympy as sy
from scipy.optimize import linprog
p=Path(__file__).resolve().parent
def part(v,k,hi):
 if k==0:
  if not v:yield ()
  return
 for a in range(min(v,hi),-1,-1):
  for z in part(v-a,k-1,a):yield(a,)+z
def stats(a):
 D=[Counter()for _ in range(len(a)+1)];D[0][0]=1
 for i,v in enumerate(a):
  for j in range(i+1,0,-1):
   for h,e in D[j-1].items():D[j][h+v]+=e
 return D
def one(n,s):
 N=n+1;b=N-s;group=[(i,j)for i in range(s+1)for j in range(b+1)if (i or j)and (i,j)<=(s-i,b-j)];q=group.index((0,b))if (0,b)in group else group.index((s,0));V={}
 for u in range(n):
  for a in part(u,s,u):
   aa=tuple(1-i for i in a);A=stats(aa)
   for g in part(n-1-u,b,n-1-u):
    bb=tuple(1-i for i in g);B=stats(bb);k=tuple(sum(v*B[j][1-h]for h,v in A[i].items())for i,j in group);V.setdefault(k,aa+bb)
 K=list(V);L=len(K);D=np.asarray(K,float).T;U=np.hstack([D,-D]);t=np.zeros(len(group));t[q]=1;ss=linprog(np.ones(2*L),A_eq=U,b_eq=t,bounds=(0,None));assert ss.success
 ix=np.where(ss.x>1e-9)[0];norm=lambda i:K[i%L]if i<L else tuple(-x for x in K[i%L]);idx=list(map(int,ix));M=sy.Matrix([norm(i)for i in idx]).T;T=sy.Matrix(list(map(int,t)));h=next(iter(sy.linsolve((M,T))));assert all(z.is_Rational and z>=0 for z in h)and M*sy.Matrix(h)==T;val=sum(h)
 eps=abs(1-U.T@ss.eqlin.marginals);cands=list(dict.fromkeys(idx+list(map(int,np.argsort(eps)[:12*len(group)]))));C=sy.Matrix([norm(i)for i in cands]);basis=[cands[i]for i in C.T.rref()[1]];M=sy.Matrix([norm(i)for i in basis]);yy=M.inv()*sy.ones(len(basis),1)
 assert len(basis)==len(group)and yy[q]==val and all(abs(sum(a*v for a,v in zip(k,yy)))<=1 for k in K)
 y=list(map(str,yy));sol=[[list(V[K[i%L]]),str(m if i<L else -m)]for i,m in zip(idx,h)if m];w=F(1,n*comb(n-1,s-1));result={'n':n,'s':s,'classes':group,'primal':sol,'dual':y,'opt':str(val)}
 print('exact',n,s,'ncols',L,'total variation',val,'excess',val-(2-sy.Rational(w.numerator,w.denominator)),flush=True)
 (p/f'transport-n{n}-s{s}.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
 for s in range(1,(n+1)//2+1):one(n,s)
