"""Exact homogeneous-monomial divisibility descent in the invariant ring.
For even degree 2k-4 the top forbidden layers translate together with k.
Any solution downstairs times a weighted homogeneous monomial belongs to the
upstairs kernel. Intersect with its principal ideal by only 42 columns."""
import numpy as np,sys,json
from pathlib import Path
from verify_79_split_witness import shapes
p=173
def null(A):
 A=np.array(A,dtype=np.int32)%p;m,n=A.shape;i=0;pv=[];free=[]
 for j in range(n):
  nz=np.flatnonzero(A[i:,j])
  if not len(nz):free.append(j);continue
  q=i+int(nz[0]);A[[q,i]]=A[[i,q]];A[i]=A[i]*pow(int(A[i,j]),-1,p)%p
  v=A[:,j].copy();v[i]=0;A=(A-v[:,None]*A[i])%p;pv.append(j);i+=1
 B=np.zeros((n,len(free)),np.int32);B[free]=np.eye(len(free),dtype=np.int32);B[pv]=-A[:i,free]%p;return B
def main(src,dst=None):
 M=np.load(src).astype(np.int32);k0=79;sh=shapes(79,154);ix={tuple(t):i for i,t in enumerate(sh)};weights=[2,3,4,5]
 for q in range(2,16):
  bet=np.array([(q//2 if not q%2 else (q-3)//2),q%2,0,0]);assert bet@weights==q
  good=np.all(sh>=bet,axis=1);V=null(M[~good]);C=M@V%p if V.shape[1] else np.empty((len(M),0),np.int32)
  small=shapes(k0-q,2*(k0-q)-4);J=np.array([ix[tuple(t+bet)] for t in small]);C=C[J];active=np.flatnonzero(C[0]) if V.shape[1] else []
  print('k,D,upper dimension,white mod',k0-q,2*(k0-q)-4,V.shape[1],bool(len(active)),flush=True)
  if dst and len(active):
   v=C[:,active[0]]*pow(int(C[0,active[0]]),-1,p)%p
   json.dump(dict(k=k0-q,D=2*(k0-q)-4,prime=p,ordering='(weighted degree,lex)',coefficients=v.tolist()),open(Path(dst)/f'four_{k0-q}_mod173.json','w'),separators=(',',':'))
if __name__=='__main__':main(*sys.argv[1:])
