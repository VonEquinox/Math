from pathlib import Path
import numpy as np,sys
from sympy.matrices.normalforms import hermite_normal_form
from sympy import Matrix
p=Path(__file__).resolve().parent;exec((p/'saturated_capacity.py').read_text().split('for nocross in')[0])
if "--avoid"in sys.argv:rs={m:e for m,e in rs.items()if not(m>>3 &1)};print("hole-avoiding saturated rows",len(rs),flush=True)
A0=np.array([[int(m>>v&1)for v in range(1,64)]+[1,int(e)]for m,e in rs.items()],dtype=np.int64).T
v=np.array([int(s!=3)for s in range(1,64)]+[0,8]);q=np.zeros(65,dtype=int);q[2]=1;w=np.zeros(65,dtype=int);w[-2:]=[1,-3]
for mod in (2,3,5,7,11,13,17,19):
 A=A0.T.copy()%mod;r=0;C=np.vstack((v,q,w))%mod
 for j in range(A.shape[1]):
  z=np.flatnonzero(A[r:,j]); 
  if not len(z):continue
  i=r+z[0];A[[i,r]]=A[[r,i]];a=A[r]*pow(int(A[r,j]),-1,mod)%mod;A[r:]=(A[r:] -A[r:,j,None]*a)%mod;A[r]=a;C=(C-C[:,j,None]*a)%mod;r+=1
 x={tuple(C[:,j])for j in range(65)if np.any(C[:,j])};print(mod,'rank',r,'quotients',x,flush=True)
if '--hnf' in sys.argv:
 B=hermite_normal_form(Matrix(A0));print('HNF',B.shape,flush=True);u=Matrix.hstack(Matrix(v),Matrix(w));v0,pars=B.gauss_jordan_solve(u);from sympy import ilcm
 rows=sorted(set(tuple(x%1 for x in r)for r in v0.tolist()));print('mod1 coefficients on k,m',rows,flush=True)
