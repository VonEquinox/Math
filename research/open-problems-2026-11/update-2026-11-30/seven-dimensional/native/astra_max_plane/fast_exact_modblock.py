#!/usr/bin/env python3
"""Modular rank: exact IEEE integer block GEMM only when proven <2^53. Small prime and no probabilistic claims."""
import numpy as np
def rank_full(a,p,blk=32):
 rows,cols=a.shape;used=0
 assert blk*(p-1)**2+p<2**53
 while min(a.shape)>0:
  m,n=a.shape;b=min(blk,n)
  if b>m:break
  panel=a[:,:b].astype(np.int64);idx=np.arange(m);z=0
  for j in range(b):
   xx=np.flatnonzero(panel[z:,j])
   if not len(xx):continue
   i=z+int(xx[0]);v=pow(int(panel[i,j]),-1,p)
   panel[[z,i]]=panel[[i,z]];idx[[z,i]]=idx[[i,z]]
   panel[z]=panel[z]*v%p
   panel[z+1:] = (panel[z+1:]-panel[z+1:,j,None]*panel[z])%p
   z+=1
  if z!=b:
   # Full rank of all columns is impossible, but this output alone is not a positive rational certificate.
   return False,used+z
  pt=a[idx[:b],:];low=a[idx[b:],:];iv=np.eye(b,dtype=np.int64);x=pt[:,:b].astype(np.int64)
  for j in range(b):
   i=j+int(np.flatnonzero(x[j:,j])[0]);x[[j,i]]=x[[i,j]];iv[[j,i]]=iv[[i,j]]
   t=pow(int(x[j,j]),-1,p);x[j]=x[j]*t%p;iv[j]=iv[j]*t%p
   v=x[:,j].copy();v[j]=0;x=(x-v[:,None]*x[j])%p;iv=(iv-v[:,None]*iv[j])%p
  assert np.array_equal(x,np.eye(b,dtype=np.int64))
  if b==n:return True,used+b
  L=(low[:,:b].astype(np.float64)@iv.astype(np.float64))%p
  # FMA vs multiply/add does not change an exact integer in this small range.
  a=((low[:,b:]-L@pt[:,b:].astype(np.float64))%p).astype(np.int64);used+=b
 return used==cols,used
if __name__=='__main__':
 import sys,time
 from four_catalan_double import matrix
 from sympy import isprime
 k=int(sys.argv[1]);p=int(sys.argv[2]);assert isprime(p)
 t=time.monotonic();sh,A=matrix(k,p)
 print('generated',k,A.shape,round(time.monotonic()-t,2),flush=True)
 ok,r=rank_full(A,p);print('checked',k,2*k-2,p,A.shape,ok,r,round(time.monotonic()-t,2),flush=True)
