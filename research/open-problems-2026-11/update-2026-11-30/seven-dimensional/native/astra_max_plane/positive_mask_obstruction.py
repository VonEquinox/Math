#!/usr/bin/env python3
"""Numerical search for a dual, then rigorous integer-only verification; no infeasibility from solver status."""
from positive_mask_search import system
from scipy.optimize import linprog
from math import gcd
import numpy as np,sys,json
from pathlib import Path
def run(k):
 D=2*k-1;ex,M=system(k,D);A=np.array(M[1:],dtype=float);nr=np.maximum(abs(A).max(axis=1),1);B=A/nr[:,None]
 m=len(B);r=linprog(np.ones(2*m),A_ub=np.c_[-B.T,B.T],b_ub=-np.ones(len(ex)),bounds=(0,None),method='highs',options={'primal_feasibility_tolerance':1e-8})
 if r.x is None:print('no dual support',k,r.status,flush=True);return
 u=(r.x[:m]-r.x[m:])/nr
 for scale in (10**3,10**7,10**11,10**15,10**19,10**24):
  mints=[round(float(f)*scale) for f in u];g=gcd(*mints) or 1;z=[m//g for m in mints];a=[sum(x*y for x,y in zip(z,v))for v in zip(*M[1:])]
  if min(a)<=0:continue
  wo=[(i,v)for i,v in enumerate(z)if v];c=dict(k=k,D=D,positive_dual=wo,min_coefficient=min(a),terms=len(ex));f=Path(__file__).parent/'certificate_examples'/f'positive_obstruction3_k{k}.json';f.write_text(json.dumps(c,separators=(',',':'))+'\n')
  print('exact positive-dual lower',k,'Dmin>=',D+1,'used',len(wo),'minstrict',min(a),flush=True);return
 print('rounded dual not certified',k,flush=True)
if __name__=='__main__':
 for k in range(int(sys.argv[1]),int(sys.argv[2])+1):run(k)
