#!/usr/bin/env python3
"""Positive trivariate dyadic mask symbols: use floating LP only to find a support; independent exact positive rationals accepted."""
from polynomial_separator_search import parts,alpha_pairs
from itertools import permutations,product
from math import comb,lcm,gcd
from pathlib import Path
from fractions import Fraction as F
import sys,json
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import qr
from sympy import Matrix,ZZ
from sympy.polys.matrices import DomainMatrix as DM
def system(k,D):
 r=3;ex=sorted(parts(r,D),key=lambda x:(sum(x),x));mo=[set(permutations(z)) for z in ex]
 rows=[[len(m)for m in mo]]
 for s in range(1,r+1):
  for a in alpha_pairs(s,r,k):
   row=[]
   for m in mo:
    ww=0
    for b in m:
     if any(b[j]<a[j]for j in range(r)):continue
     t=(-1)**((sum(b[:s])-sum(a[:s]))%2)
     for i,j in zip(a,b):t*=comb(j,i)
     ww+=t
    row.append(ww)
   if any(row):rows.append(row)
 return ex,rows
def run(k,D):
 ex,M=system(k,D);rhs=[1]+[0]*(len(M)-1);A=np.asarray(M,dtype=float);fac=np.maximum(np.max(np.abs(A),axis=1),1);B=A/fac[:,None];c=np.array(rhs)/fac
 res=linprog(np.zeros(len(ex)),A_eq=B,b_eq=c,bounds=(0,None),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 if res.x is None:print("no numerical support",k,D,res.status,flush=True);return False
 for tol in (1e-8,1e-12,1e-15):
  ix=[j for j,v in enumerate(res.x)if v>tol]
  Q=DM.from_list([[v[j] for j in ix]+[z]for v,z in zip(M,rhs)],ZZ).to_sparse()
  R,den,pv=Q.rref_den(method='FF');N=len(ix)
  if N in pv:continue
  y=[0]*N;sp=R.to_dok()
  for i,j in enumerate(pv):y[j]=int(sp.get((i,N),0))
  den=int(den);g=gcd(den,*y);den//=g;y=[t//g for t in y]
  if den<0:den=-den;y=[-t for t in y]
  if min(y)<0:continue
  assert sum(y[t]*M[0][j]for t,j in enumerate(ix))==den and all(not sum(y[t]*M[l][j]for t,j in enumerate(ix))for l in range(1,len(M)))
  jj=[dict(exponents=ex[j],weight=y[t])for t,j in enumerate(ix)if y[t]];cer=dict(n=3,k=k,total_degree=D,denominator=den,terms=jj)
  p=Path(__file__).parent/'certificate_examples'/f'positive_filter_n3_k{k}_D{D}.json';p.write_text(json.dumps(cer,separators=(',',':'))+'\n')
  print('exact positive support',k,D,len(jj),'den',den,flush=True);return True
 print('failed exact certification',k,D,flush=True);return False
if __name__=='__main__':
 from math import ceil
 for k in range(int(sys.argv[1]),int(sys.argv[2])+1):
  for D in range(max(3,ceil(11*k/6)),2*k+2):
   if run(k,D):break
