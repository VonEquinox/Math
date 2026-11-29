"""Compact exact fractional spectrum search in moderate dimensions. Normalized columns consumed from native integer DP."""
from pathlib import Path
from math import comb
from fractions import Fraction as F
import numpy as np,subprocess,sys,json,warnings
from scipy.optimize import linprog
warnings.filterwarnings('ignore')
P=Path(__file__).parent
def collect(N,r):
 proc=subprocess.run(['/tmp/sparsefeatures',str(N),str(r)],stdout=subprocess.PIPE,check=True)
 raw=np.frombuffer(proc.stdout,dtype='int64');B=[];X=[];i=0;t=N//2
 while i<len(raw):
  l=raw[i];B.append(tuple(raw[i+1:i+1+l]));X.append(raw[i+1+l:i+1+l+t]);i+=1+l+t
 A=np.array(X);den=np.array([comb(N,s)for s in range(1,t+1)],dtype=float)
 return B,A,den
def go(N,r):
 B,A,D=collect(N,r);H=sum(1/j for j in range(1,N));mat=(A/D).T;V=linprog(np.ones(len(B)),A_ub=-mat,b_ub=-np.ones(mat.shape[0]),options=dict(threads=1,presolve=True));print('N',N,'s',r,'eligible',len(B),'H',H,'tau',V.fun,'gap',V.fun-H,'nonzero roots',sum(V.x>1e-8),flush=True)
 if V.fun-H>1e-7:
  d=-V.ineqlin.marginals
  for f in [100,1000,10000,100000,1000000,10**7,10**8,10**9]:
   y=np.rint(d*f).astype(int);mx=(mat.T@y).max()
   if sum(y)>H*mx+1e-7:break
  cert=dict(N=N,smin=r,mode='no',weights=y.tolist());(P/'certificate_examples'/f'sparseQuick_N{N}_s{r}_no.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
 else:
  z=linprog(np.zeros(len(B)),A_eq=mat,b_eq=np.ones(len(D)),options=dict(threads=1));assert z.success;I=np.flatnonzero(z.x>1e-8);import sympy as sp
  M=sp.Matrix(A[I].T.tolist());rhs=sp.Matrix([comb(N,i)for i in range(1,len(D)+1)]);x,p=M.gauss_jordan_solve(rhs);assert not p.rows and all(v>0 for v in x)
  cert=dict(N=N,smin=r,mode='yes',weights=[(list(map(int,B[j])),str(v))for j,v in zip(I,x)]);(P/'certificate_examples'/f'sparseQuick_N{N}_s{r}_yes.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
if __name__=='__main__':go(*map(int,sys.argv[1:]))
