"""Exploratory first-period search with single-negative augmented orbits; only successful native integer multiplicities are evidence."""
from math import comb,lcm
from fractions import Fraction as F
from pathlib import Path
import json,sys
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
def go(N,T=2):
 n=N-1;K=lcm(*(t*(N-t)for t in range(1,N)));s=n//2+1 if N%2==0 else N//2
 e=np.array([[1]+[comb(t-1,a-1)+comb(N-t-1,a-1)for a in range(3,N)]for t in range(1,N//2+1)],dtype='int64');y=np.array([K//(t*(N-t))for t in range(1,N//2+1)],dtype='int64');ub=[min(y[i]//int(e[i,j])for i in range(len(y))if e[i,j])for j in range(e.shape[1])]
 if N<=32:
  r=milp(np.zeros(e.shape[1]),integrality=np.ones(e.shape[1]),bounds=Bounds(0,ub),constraints=LinearConstraint(e,y,y),options={'time_limit':T,'mip_rel_gap':0,'presolve':True})
  if r.x is not None:
   w=list(map(int,np.rint(r.x)));assert all(sum(int(z)*c for z,c in zip(row,w))==int(Y)for row,Y in zip(e,y));print(N,K,'yes',w,flush=True);return w
  print(N,K,'?',r.status,flush=True)
if __name__=='__main__':
 out={}
 for n in map(int,sys.argv[1:]):
  x=go(n);out[n]=x
 (Path(__file__).parent/'certificate_examples'/'full_sym_first_small.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
