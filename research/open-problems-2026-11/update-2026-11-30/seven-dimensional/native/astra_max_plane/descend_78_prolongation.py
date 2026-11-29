"""Intersect the computed full modular nullspace upstairs with the image of
a PROJECTIVELY S5-symmetric prolongation. No row matrices constructed.
The prolongation is lower triangular by weight, diagonal k-w, so only its
last shell remains after exact back substitution."""
import numpy as np,sys,json
from pathlib import Path
from descend_79_kernel import null
from verify_79_split_witness import shapes
def run(k,p,M,out=None):
 SH=shapes(k+1,2*(k+1)-4);cap=k-2;ix={tuple(u):i for i,u in enumerate(SH)};R=M.astype(np.int64).copy()%p;wt=SH@(np.arange(4)+2);P=R.copy()*0;iv5=pow(5,-1,p);C=-32*iv5%p
 for i,u in enumerate(SH):
  w=int(wt[i])
  if w>cap:break
  N=R[i]*pow(k-w,-1,p)%p;P[i]=N
  if not np.any(N):continue
  def sub(z,c):
   j=ix[tuple(z)];R[j]=(R[j]-(int(c)%p)*N)%p
  for q,d in enumerate(u):
   if not d:continue
   z=u.copy();z[q]-=1;r=q+2
   if r<5:
    v=z.copy();v[q+1]+=1;sub(v,-4*(r+1)*int(d))
   if r>2:
    v=z.copy();v[q-1]+=1;v[0]+=1;sub(v,8*iv5*(6-r)*int(d))
  if w!=cap:
   v=u.copy();v[0]+=1;sub(v,C*(w-cap))
 top=wt>cap;K=null(R[top]);low=P[~top]@K%p;active=np.flatnonzero(low[0]) if K.shape[1] else []
 print('k,D,up dim,shell constraints,preimage dim,white allowed',k,2*k-4,M.shape[1],R[top].shape,K.shape[1],bool(len(active)),flush=True)
 if out and len(active):
  u=low[:,active[0]];u=u*pow(int(u[0]),-1,p)%p
  json.dump(dict(k=k,D=2*k-4,prime=p,ordering='(weighted degree,lex)',coefficients=u.tolist()),open(out,'w'),separators=(',',':'))
 return low.astype(np.int32)
if __name__=='__main__':
 M=np.load(sys.argv[1]);r=run(78,173,M,sys.argv[2] if len(sys.argv)>2 else None)
 if len(sys.argv)>3:np.save(sys.argv[3],r.astype(np.uint8))
