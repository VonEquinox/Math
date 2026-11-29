"""Try to prove/disprove unique 6-dimensional cut in a 16-row 6-cover. This script's floating infeasibility is not a certificate. """
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog,milp,Bounds,LinearConstraint
import sys
U={}
for s in range(1,128):
 if s.bit_count()<=3:
  a=(s&3).bit_count();b=s.bit_count()-a;U.setdefault((a,b),[]).append(s)
K=sorted(U);D=[6*len(U[k])-sum((s&3).bit_count()==1 for s in U[k])for k in K]
ss=[(3,(0,1,1,1,1,1,1)),(1,(-1,0,0,0,1,1,1)),(2,(0,0,0,1,1,1,1)),(1,(-1,-1,0,1,1,1,1)),(1,(-2,-1,1,1,1,1,1))]
C={};cols={}
for r,(d,c)in enumerate(ss):
 for a in set(combinations(c,2)):
  b=list(c)
  for i in a:b.remove(i)
  z=a+tuple(b);v=tuple(sum(sum(z[i]for i in range(7)if s>>i&1)==d for s in U[k])for k in K);cols[r,a]=v
  C.setdefault(v,(r,a))
print('cost pattern',K,D,'native grouped',len(C));A=np.array(list(C)).T;G=len(C);Z=np.vstack((A,np.ones(G,int)));rng=np.random.default_rng(74)
for obj in [np.zeros(G),np.array([int(v[0]==1)for v in C.values()])]:
 z=milp(obj,constraints=LinearConstraint(Z,D+[15],[600]*8+[15]),integrality=np.ones(G),bounds=Bounds(0,15),options={'time_limit':60});print('grouped',z.message,z.fun,[(C[v],round(x))for v,x in zip(C,z.x)if x>=.5]if z.x is not None else '')
