import numpy as np
from scipy.optimize import nnls, least_squares
from concurrent.futures import ThreadPoolExecutor
from residual_screen import *
def solve(item):
 d,B,C,S,r=item
 M=np.array([[fl(q) for q in row] for row in S])
 M/=M.max(axis=1)[:,None]
 n,m=M.shape
 k=11-d
 best=float('inf')
 bestX=[]
 rng=np.random.default_rng(1952+B+C)
 for it in range(15):
  W=rng.uniform(.05,.9,(n,k))
  H=rng.uniform(.05,.9,(k,m))
  for lp in range(100):
   H=np.column_stack([nnls(W,col,maxiter=500)[0] for col in M.T])
   W=np.vstack([nnls(H.T,row,maxiter=500)[0] for row in M])
  err=np.linalg.norm(W@H-M)
  if err<best:best=err;bestX=[W.tolist(),H.tolist()]
  if best<1e-10: break
 print(d,B,C,(n,m),'ordinary',r,'error',best,flush=True)
 return [d,B,C,best,bestX]
if __name__=='__main__':
 W=smaller_screen()
 W=sorted([z for z in W if z[0] in (6,7)],key=lambda z:-z[0])
 # process sequentially; NNLS calls are small
 out=[solve(item) for item in W]
 (here/'residual_nmf.json').write_text(json.dumps(out)+'\n')
