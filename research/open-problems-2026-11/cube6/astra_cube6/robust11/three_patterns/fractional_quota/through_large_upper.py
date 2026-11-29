"""Exact constructive upper bounds on J(b). The LP selects an orbit mixture; a rounded mixture is checked against *integer* counts in every subset-size class and repaired by an exact rational common factor."""
import math as m
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import numpy as np
from scipy.optimize import linprog
import sys,json
p=Path(__file__).resolve().parent
def count(b,shape):
 s=1+sum(shape);z=b-s-len(shape);assert z>=0
 gr=list(Counter(shape).items());g=[0]*(b+1)
 def rec(i,r,w,num):
  if i==len(gr):
   if w+1<=s:g[r+w+1]+=num*m.comb(s,w+1)
  else:
   t,k=gr[i]
   for h in range(k+1):rec(i+1,r+h,w+h*t,num*m.comb(k,h))
 rec(0,0,0,1);d=[0]*(b+1);zw=[m.comb(z,j)for j in range(z+1)]
 for i,x in enumerate(g):
  if x:
   for j,v in enumerate(zw):d[i+j]+=v*x
 return d[1:b]
def shapes(b):
 D={()}
 for L in range(1,b):# L total negative mass, s=L+1
  for r in range(1,min(L,b-L-1)+1):
   lo,rem=divmod(L,r);D.add((lo,)*(r-rem)+(lo+1,)*rem)
   if r>1:D.add((1,)*(r-1)+(L-r+1,))
   if r==2:
    for i in range(1,L//2+1):D.add((i,L-i))
   if r==3 and b<=40:
    for i in range(1,L//3+1):
     for j in range(i,(L-i)//2+1):D.add((i,j,L-i-j))
 return sorted(D)
def one(b):
 T=shapes(b);cs=[count(b,v)for v in T];D=[m.comb(b,j)for j in range(1,b)];A=np.asarray([[z/d for z,d in zip(v,D)]for v in cs]).T
 z=linprog(np.ones(len(T)),A_ub=-A,b_ub=-np.ones(b-1),bounds=(0,None),method='highs');assert z.success
 ix=[i for i,x in enumerate(z.x)if x>1e-12];k=10**10;w=[m.ceil(z.x[i]*k)for i in ix];h=[F(sum(cs[i][j]*x for i,x in zip(ix,w)),k*D[j]) for j in range(b-1)];scale=min(1,min(h));y=[F(x,k)/scale for x in w];q=sum(y);delta=q-sum(F(1,j)for j in range(1,b));assert min(h)/scale>=1
 doc=dict(b=b,J_upper=str(q),delta_upper=str(delta),primal=[[T[i],str(v)]for i,v in zip(ix,y)]);(p/f'through-upper-{b}.json').write_text(json.dumps(doc,separators=(',',':'))+'\n');print('b',b,'valid exact upper',float(q),'delta J-H_(b-1) <=',float(delta),'labels',len(T),'active',len(ix),flush=True)
if __name__=='__main__':
 for b in map(int,sys.argv[1:]):one(b)
