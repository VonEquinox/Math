"""Same modular block eliminator, recut into uint8 matrix + small two-dimensional float32 stripes. All accumulator sums < 2^24."""
import numpy as np,time,resource,sys
from five_centered_even_blocks import make
def low_peak_full(A,p,blk=96):
 m,n=A.shape; assert A.dtype==np.uint8 and p<256 and blk*(p-1)**2+p <2**24
 for o in range(0,n,blk):
  b=min(blk,n-o);P=A[o:,o:o+b].astype(np.int32);nrows=len(P)
  if nrows<b:return False,o
  for j in range(b):
   nz=np.flatnonzero(P[j:,j])
   if not len(nz):return False,o+j
   z=j+int(nz[0])
   if z!=j:P[[z,j]]=P[[j,z]];A[[o+j,o+z],o:]=A[[o+z,o+j],o:]
   P[j]=P[j]*pow(int(P[j,j]),-1,p)%p
   P[j+1:] = (P[j+1:]-P[j+1:,j,None]*P[j])%p
  if o+b==n:return True,n
  PP=A[o:o+b,o:o+b].astype(np.int32);iv=np.eye(b,dtype=np.int32)
  for j in range(b):
   z=j+int(np.flatnonzero(PP[j:,j])[0])
   if z!=j:PP[[j,z]]=PP[[z,j]];iv[[j,z]]=iv[[z,j]]
   u=pow(int(PP[j,j]),-1,p);PP[j]=PP[j]*u%p;iv[j]=iv[j]*u%p
   t=PP[:,j].copy();t[j]=0;PP=(PP-t[:,None]*PP[j])%p;iv=(iv-t[:,None]*iv[j])%p
  assert np.array_equal(PP,np.eye(b,dtype=np.int32))
  iv=iv.astype(np.float32);top=A[o:o+b,o+b:].astype(np.float32)
  for s in range(o+b,m,128):
   e=min(s+128,m);L=((A[s:e,o:o+b].astype(np.float32)@iv).astype(np.int32)%p).astype(np.float32)
   for t in range(o+b,n,3072):
    v=min(t+3072,n);rr=t-(o+b)
    C=(L@top[:,rr:rr+(v-t)]).astype(np.int32)
    C-=A[s:e,t:v];np.negative(C,out=C);np.remainder(C,p,out=C);A[s:e,t:v]=C
  if (o//blk)%20==0:print('pivots',o+b,'of',n,flush=True)
 return True,n
if __name__=='__main__':
 k,D,p,ns,per=map(int,sys.argv[1:]);now=time.monotonic();A=make(k,D,p,ns,per)
 print('memory after generation',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True)
 ok,r=low_peak_full(A,p)
 print(k,D,p,'full minor',ok,r,'RSS',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'time',round(time.monotonic()-now,2),flush=True)
