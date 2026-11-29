"""Projective S5-symmetric WHITE jets in five squared-centered coordinates.
Every row is a true rational ordinary degree condition, evaluated modulo p.
A full minor rules out a protected polynomial; a deficient minor proves nothing positive.
"""
from itertools import combinations
from math import comb
import sys,time,random,resource
import numpy as np
from four_catalan_third import compact_full
def build(k,D,p,ns,nrows_filter=0):
 L=k-1;rng=random.Random(728453712);rng2=random.Random(381249)
 assert p>k and p<256 and all(p%d for d in range(2,int(p**.5)+1)) and p not in [2,5]
 sh=[]
 for a in range(L//2+1):
  for b in range((L-2*a)//3+1):
   for c in range((L-2*a-3*b)//4+1):
    for d in range((L-2*a-3*b-4*c)//5+1):sh.append((a,b,c,d))
 sh.sort(key=lambda v:(sum((i+2)*x for i,x in enumerate(v)),v))
 sh=np.array(sh,dtype=np.int32);wt=sh@np.array([2,3,4,5],dtype=np.int32);w=np.arange(k,dtype=np.int32)
 rows=[(s,ll)for s in range(16)for ll in range(L,(D-s.bit_count())//2,-1) if ll>=0]; nr=len(rows)
 nrows_filter=nrows_filter or nr; assert 1<=nrows_filter<=nr
 mat=np.empty((ns*nrows_filter,len(sh)),dtype=np.uint8);jrow=0
 inv=[0]+[pow(i,-1,p)for i in range(1,k+1)]
 coeff=np.empty((k,k),dtype=np.int32);coeff[:,0]=1
 for h in range(1,k):coeff[:,h]=coeff[:,h-1]*(D*inv[2]-w-h+1)%p*inv[h]%p
 diag={}
 for s,l in rows:
  if l not in diag:
   m=l-w[:,None]-w[None,:];diag[l]=np.where(m<0,k,m)
 bc=np.array([comb(2*i,i)%p for i in range(k)],dtype=np.int32)
 maxby=np.bincount(wt).max()
 print('projective symmetric squared white jets: k,D,p,n_dirs,rows/per,size,max-shell',k,D,p,ns,nrows_filter,mat.shape,maxby,flush=True)
 for j in range(ns):
  v=[rng.randrange(p)for i in range(4)];mean=sum(v)*inv[5]%p; cent=[(a-mean)%p for a in v+[0]]
  E=[1]+[0]*5
  for a in cent:
   for i in reversed(range(1,6)):E[i]=(E[i]+a*E[i-1])%p
  assert E[1]==0
  value=np.ones(len(sh),dtype=np.int32)
  for i,e in enumerate(E[2:]):
   pw=np.array([pow(e,t,p)for t in range(1+L//(2+i))],dtype=np.int32)
   value=value*pw[sh[:,i]]%p
  delta=np.array([pow(-4*mean,i,p)for i in range(k)],dtype=np.int32)
  Z=coeff*delta[None,:]%p
  hs=[np.array([int(i==0) for i in range(k)],dtype=np.int32)]
  one=[bc*np.array([pow(a,i,p)for i in range(k)],dtype=np.int32)%p for a in v]
  for s in range(1,16):
   bit=s&-s;hs.append(np.convolve(hs[s^bit],one[bit.bit_length()-1])[:k]%p)
  targets=(rows if nrows_filter==nr else rng2.sample(rows,nrows_filter))
  for s,l in targets:
   H=np.append(hs[s],np.int32(0));jv=(Z*H[diag[l]]).sum(axis=1)%p
   mat[jrow]=value*jv[wt]%p;jrow+=1
 assert len(mat)==jrow
 return mat
def run(k,D,p,ns,nrows_filter=0):
 st=time.monotonic();A=build(k,D,p,ns,nrows_filter)
 print('generated seconds',round(time.monotonic()-st,2),flush=True)
 ok,r=compact_full(A,p)
 print('k,D,p',k,D,p,'full nonzero minor',ok,'number of pivots',r,'time',round(time.monotonic()-st,2),'maxresident MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True)
 return ok,r
if __name__=='__main__':run(*map(int,sys.argv[1:]))
