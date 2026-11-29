#!/usr/bin/env python3
"""Exact symmetric polynomial separator on the r-cube, rational Hasse derivatives.
Only report existence when the full integer identity M a=b is checked."""
from itertools import permutations,product
from math import comb,lcm,gcd
from fractions import Fraction
from collections import defaultdict
from sympy.polys.matrices import DomainMatrix as DM
from sympy.polys.domains import ZZ,QQ
import numpy as np,sys,json
from pathlib import Path
def parts(r,D,lo=0):
 if not r:yield ();return
 for x in range(lo,D//r+1):
  for b in parts(r-1,D-x,x):yield (x,)+b
def alpha_pairs(s,r,k):
 for x in parts(s,k-1):
  for y in parts(r-s,k-1-sum(x)):yield x+y
def syst(r,k,degree):
 exps=sorted(parts(r,degree),key=lambda x:(sum(x),x));mons=[list(set(permutations(e)))for e in exps];f={}
 for s in range(1,r+1):
  for a in alpha_pairs(s,r,k):
   row=[]
   for m in mons:
    v=0
    for b in m:
     if a[s:]!=b[s:]:continue
     p=1
     for i in range(s):
      if a[i]>b[i]:p=0;break
      p*=comb(b[i],a[i])
     v+=p
    row.append(v)
   if any(row):f[tuple(row)]=0
 u=(1,)+(0,)*(len(exps)-1); rows=list(f)+[u];bs=[0]*len(f)+[1]
 return exps,rows,bs
def solve(r,k,D,save=True):
 ex,rows,rhs=syst(r,k,D);R=DM.from_list([list(v)+[b] for v,b in zip(rows,rhs)],ZZ).to_sparse()
 RR,den,piv=R.rref_den(method='FF'); N=len(ex)
 if N in piv:return None
 data=RR.to_dok(); x=[0]*N
 for i,j in enumerate(piv):x[j]=int(data.get((i,N),0))
 den=int(den);g=gcd(den,*x);den//=g;x=[a//g for a in x]
 if den<0:den=-den;x=[-a for a in x]
 assert all(sum(a*b for a,b in zip(v,x))==den*h for v,h in zip(rows,rhs))
 terms=[(e,v)for e,v in zip(ex,x)if v]
 if save:
  f=Path(__file__).parent/'certificate_examples'/f'jeps_r{r}_k{k}_D{D}.json'
  f.write_text(json.dumps(dict(r=r,k=k,degree=D,scale=den,symmetric_monomials=terms),separators=(',',':'))+'\n')
 return terms
if __name__=='__main__':
 r=int(sys.argv[1]);mh=int(sys.argv[2])
 for k in range(1,mh+1):
  # Complete-intersection Bezout lower bound; test every value thereafter.
  lo=((2**r-1)*k+2**(r-1)-1)//2**(r-1)
  for D in range(lo,r+2*k):
   P=solve(r,k,D)
   if P is not None:
    print('r,k,D,size',r,k,D,len(P),'lower Bezout',lo,flush=True);break
