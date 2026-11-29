"""Construct real positive high-support optimum under a restricted high-dimensional orbit library via dual row generation."""
import json,numpy as np,sys,subprocess,struct,warnings
from scipy.optimize import linprog
from math import comb
from fractions import Fraction as F
from pathlib import Path
from sympy import Matrix
warnings.filterwarnings('ignore');P=Path(__file__).parent
N,r,dep=map(int,sys.argv[1:4]);m=N//2;raw=subprocess.run(['/tmp/sparshape',str(N),str(r),str(dep)],stdout=subprocess.PIPE,check=True).stdout;i=0;B=[];M=[];H=sum(F(1,i)for i in range(1,N))
while i<len(raw):
 n=struct.unpack_from('i',raw,i)[0];i+=4;q=struct.unpack_from('i'*n,raw,i);i+=4*n;b=np.frombuffer(raw,dtype='float64',count=m,offset=i);i+=8*m;B.append(q);M.append(b)
A=np.array(M);rand=np.random.default_rng(852);ids=np.unique(np.r_[rand.choice(len(A),size=min(1500,len(A)),replace=False),np.arange(min(400,len(A))),np.arange(len(A)-300,len(A))])
for j in range(30):
 mat=A[ids];z=linprog(-np.ones(m),A_ub=mat,b_ub=np.ones(len(mat)),options=dict(threads=1,dual_feasibility_tolerance=1e-9,primal_feasibility_tolerance=1e-9));assert z.success;u=z.x;price=A@u;mx=max(price);print(j,len(ids),sum(u)-float(H),sum(u)/mx-float(H),flush=True)
 if sum(u)-float(H)<=1e-9:
  zz=linprog(np.zeros(len(ids)),A_eq=mat.T,b_eq=np.ones(m),options=dict(threads=1,dual_feasibility_tolerance=1e-9,primal_feasibility_tolerance=1e-9));assert zz.success
  J=ids[np.flatnonzero(zz.x>1e-9)];break
 if mx<=1+1e-9:print('partial pool HOLD; no completeness statement');sys.exit()
 ind=np.argpartition(-price,min(400,len(price)-1))[:400];ids=np.unique(np.r_[ids,ind[price[ind]>1+1e-9]])
else:sys.exit()
# Recompute exact counts from negative subsets for the active basis; a basis deficient due to numerical conditioning is NOT evidence.
def row(q):
 p=2+sum(q)-len(q);z=N-2-sum(q);d={(0,0):1}
 for a in q:
  old=d;d=old.copy()
  for (h,j),v in old.items():
   if h+a<m:d[h+a,j+1]=d.get((h+a,j+1),0)+v
 return [sum(s*comb(p,1+h-j)*comb(z,t-1-h)for (h,j),s in d.items()if 0<=1+h-j<=p and 0<=t-1-h<=z)for t in range(1,m+1)]
qs=[B[j]for j in J];V=Matrix([row(q)for q in qs]).T;ds=Matrix([comb(N,t)for t in range(1,m+1)]);x,ps=V.gauss_jordan_solve(ds);assert not ps.rows and all(i>0 for i in x)
O=[((*q,*((1,)*(N-2-sum(q)))),str(v))for q,v in zip(qs,x)];C=dict(N=N,smin=r,mode='yes',weights=O);(P/'certificate_examples'/f'sparseFast_N{N}_s{r}.json').write_text(json.dumps(C,separators=(',',':'))+'\n');print('EXACT YES',N,r,len(qs),flush=True)
