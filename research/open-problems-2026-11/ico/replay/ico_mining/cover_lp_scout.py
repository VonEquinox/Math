from scipy.optimize import linprog
from scipy.sparse import lil_matrix
from pathlib import Path
import sys
p=Path(sys.argv[1])
with p.open() as f:
 n,c,k=map(int,next(f).split());A=lil_matrix((c,n));b=[]
 for i,line in enumerate(f):
  v=tuple(map(int,line.split()));A[i,list(v[2:])]=-1;b.append(-v[0])
res=linprog([1]*n,A_ub=A.tocsr(),b_ub=b,bounds=(0,None),method='highs')
print(res.status,res.message,res.fun)
if res.success:
 import numpy as np
 dual=np.flatnonzero(res.ineqlin.marginals)
 print('Dual nonzeros',len(dual))
 for i in dual: print(i,res.ineqlin.marginals[i])
