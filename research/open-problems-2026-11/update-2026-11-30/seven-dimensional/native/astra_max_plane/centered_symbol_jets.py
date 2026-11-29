#!/usr/bin/env python3
"""S_{n+1}-centered homogeneous jets. A nonzero evaluated minor proves impossibility; sampled consistency is NOT a proof."""
from itertools import combinations
from math import comb
import sys,random,time
from pathlib import Path
import numpy as np
def sh(degs,L):
 if not degs:yield ();return
 for a in range(1+L//degs[0]):
  for b in sh(degs[1:],L-a*degs[0]):yield (a,)+b
def mel(k,D,n=4,p=100003,over=32,seed=732921,ret=False):
 N=n+1;L=k-1;degs=list(range(2,N+1)); shapes=sorted(sh(degs,L),key=lambda a:(sum(x*y for x,y in zip(a,degs)),a))
 ncol=len(shapes);w=np.array([sum(x*y for x,y in zip(a,degs))for a in shapes],dtype=np.int64);aa=np.array(shapes); nr=0;rows=[];rng=random.Random(seed)
 sets=[(s,l) for z in range(D%2,N+1,2)for s in combinations(range(N),z)for l in range(max(0,(D-z)//2+1),L+1)]
 c=np.array([(-1)**i*comb(2*i,i)%p for i in range(k)],dtype=np.int64)
 if not sets:return 'no-constraints'
 while nr<ncol+over:
  y=[rng.randrange(p) for i in range(n)]; y.append((-sum(y))%p)
  e=[1]
  for z in y:e=[(a+b*z)%p for a,b in zip(e+[0],[0]+e)]
  ev=np.ones(ncol,dtype=np.int64)
  for j,(d,v) in enumerate(zip(degs,e[2:])):
   pw=np.array([pow(v,t,p)for t in range(L//d+1)],dtype=np.int64)
   ev=ev*pw[aa[:,j]]%p
  one=[c*np.array([pow(a,j,p)for j in range(k)],dtype=np.int64)%p for a in y];arr={():np.array([1]+[0]*L,dtype=np.int64)}
  def hh(s):
   if s not in arr:arr[s]=np.convolve(hh(s[:-1]),one[s[-1]])[:k]%p
   return arr[s]
  for s,l in sets:rows.append(np.where(w<=l,hh(s)[(l-w)%k]*ev%p,0))
  nr+=len(sets)
 a=np.array(rows,dtype=np.int64);R,C=a.shape
 if ret:return shapes,a
 st=time.monotonic();i=0;ps=[]
 for j in list(range(1,C))+[0]:
  r=np.flatnonzero(a[i:,j])
  if not r.size:continue
  z=i+int(r[0])
  if z!=i:a[[i,z]]=a[[z,i]]
  a[i]=a[i]*pow(int(a[i,j]),-1,p)%p
  # Standard block reduction: no hidden BLAS rounding.
  if i+1<R:a[i+1:] = (a[i+1:]-a[i+1:,j,None]*a[i])%p
  i+=1;ps.append(j)
  if i==R:break
 result='NO-exact-minor' if i==C else ('possible-not-certified' if 0 not in ps else 'NO-only-mod')
 print('centered',n,k,D,'sample rows',R,'cols',C,'rank',i,'result',result,'p',p,'seconds',round(time.monotonic()-st,1),flush=True)
 return result
if __name__=='__main__':
 n,d,k1,k2=map(int,sys.argv[1:5]);ov=int(sys.argv[5]) if len(sys.argv)>5 else 32
 for k in range(k1,k2+1):mel(k,2*k-d,n=n,over=ov)
