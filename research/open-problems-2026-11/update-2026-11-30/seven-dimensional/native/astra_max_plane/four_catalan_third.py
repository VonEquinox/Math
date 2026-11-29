"""n=4, D=2k-3. Sample univariate evaluations, with exact mod-p minors.
No positive assertion for modular consistency. In-place uint8 rank and exact FP32 GEMM."""
from itertools import permutations,combinations
from math import comb
import sys,random,time,resource
import numpy as np
from verify_second_gap_by_values import partition
def compact_full(A,p,blk=96):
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
  for s in range(o+b,m,384):
   e=min(s+384,m);L=(A[s:e,o:o+b].astype(np.float32)@iv).astype(np.int32)%p
   C=(L.astype(np.float32)@top).astype(np.int32)
   A[s:e,o+b:]=(A[s:e,o+b:].astype(np.int32)-C)%p
  if (o//blk)%20==0:print('pivots',o+b,'of',n,flush=True)
 return True,n
def run(k,p,ns):
 st=time.monotonic();L=k-1;cap=L-11;assert all(p%i for i in range(2,int(p**.5)+1)) and p>2*L and p<256
 sh=[v for d in range(cap+1) for v in partition(d,4)]
 sizes=np.array([sum(x) for x in sh],dtype=np.int32);exps=[];beg=[]
 for s in sh:beg.append(len(exps));exps.extend(sorted(set(permutations(s))))
 exps=np.array(exps,dtype=np.uint8);beg=np.array(beg);n=len(sh)
 cat=[comb(2*i,i)//(i+1)%p for i in range(L+1)]
 c=np.array([0]+[-2*cat[i-1]%p for i in range(1,L+1)],dtype=np.int32)
 rr=np.array([0,0]+[((2*i-3)*pow(cat[i-1],-1,p))%p for i in range(2,L+1)],dtype=np.int32)
 A=np.empty((17*ns,n),dtype=np.uint8);rng=random.Random(142352951);row=0
 for it in range(ns):
  s=[rng.randrange(1,p) for _ in range(4)]
  powers=np.array([[pow(x,j,p) for j in range(L+1)] for x in s],dtype=np.int32)
  v=np.ones(len(exps),dtype=np.int32)
  for j in range(4):v=v*powers[j,exps[:,j]]%p
  val=np.add.reduceat(v,beg)%p
  e=np.array([1],dtype=np.int32)
  for x in s:e=np.convolve(e,np.array([1,-2*x,x*x%p],dtype=np.int32))%p
  series={():np.array([1]+[0]*L,dtype=np.int32)}
  def fun(T):
   if T not in series:series[T]=np.convolve(fun(T[:-1]),c*powers[T[-1]]%p)[:L+1]%p
   return series[T]
  for h in (2,3,4):
   for T in combinations(range(4),h):
    z=fun(T)
    for off in range(2 if h==2 else 1):
     mom=z if not off else np.concatenate(([0],z[:-1]))
     weights=np.convolve(e,mom*rr%p)[:L+1]%p
     A[row]=val*weights[L-sizes]%p;row+=1
 assert row==len(A)
 print('k,D,p,size',k,2*k-3,p,A.shape,'generation',round(time.monotonic()-st,2),'rss MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True)
 ok,r=compact_full(A,p)
 print('k',k,'D',2*k-3,'full minor',ok,'pivots',r,'time',round(time.monotonic()-st,2),'RSS MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
