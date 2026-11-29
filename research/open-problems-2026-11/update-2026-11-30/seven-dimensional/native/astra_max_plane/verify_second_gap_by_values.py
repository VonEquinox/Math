#!/usr/bin/env python3
"""Independent n=4, D=2k-2 rank certificate. Evaluate one-variable generating series at integer label assignments instead of extracting individual four-variable monomial rows. Only a full minor certifies anything."""
from itertools import permutations,combinations
from math import comb
import sys,random,time,json
from pathlib import Path
import numpy as np
from fast_exact_modblock import rank_full
def partition(total,parts,lo=0):
 if parts==0:
  if total==0:yield ()
  return
 if parts==1:
  if total>=lo:yield(total,)
  return
 for a in range(lo,total//parts+1):
  for rest in partition(total-a,parts-1,a):yield(a,)+rest
def run(k=39,p=65521,ns=650):
 start=time.monotonic();L=k-1;cap=L-10;sh=[v for w in range(cap+1)for v in partition(w,4)];sizes=np.array([sum(x)for x in sh],dtype=np.int64)
 exps=[];beg=[]
 for s in sh:beg.append(len(exps));exps.extend(set(permutations(s)))
 ee=np.array(exps,dtype=np.int64);beg=np.array(beg)
 cat=[comb(2*s,s)//(s+1)%p for s in range(L+1)]
 cw=np.array([0]+[(-2*cat[s-1])%p for s in range(1,L+1)],dtype=np.int64)
 rr=np.array([0,0]+[((2*m-3)*pow(cat[m-1],-1,p))%p for m in range(2,L+1)],dtype=np.int64)
 rng=random.Random(700099309);blocks=[]
 for ix in range(ns):
  s=[rng.randrange(p) for _ in range(4)];powers=np.array([[pow(x,v,p) for v in range(L+1)] for x in s],dtype=np.int64)
  ev=np.ones(len(exps),dtype=np.int64)
  for i in range(4):ev=ev*powers[i,ee[:,i]]%p
  ev=np.add.reduceat(ev,beg)%p
  e=np.array([1],dtype=np.int64)
  for a in s:e=np.convolve(e,np.array([1,-2*a,a*a%p],dtype=np.int64))%p
  series={():np.array([1]+[0]*L,dtype=np.int64)}
  def conv(T):
   if T not in series:series[T]=np.convolve(conv(T[:-1]),cw*powers[T[-1]]%p)[:L+1]%p
   return series[T]
  for h in (2,3):
   for T in combinations(range(4),h):
    moment=conv(T)*rr%p
    # [t^L] of spring(monomial)*all 1- and 2-axis factors,
    # m_alpha transform included in rr before the final convolution.
    bydegree=np.convolve(e,moment)[:L+1]%p
    blocks.append(ev*bydegree[L-sizes]%p)
 mat=np.stack(blocks);print('independent signs-series rows',mat.shape,'k',k,'degree',2*k-2,'p',p,'generation',round(time.monotonic()-start,2),flush=True)
 yes,r=rank_full(mat,p,32);print('full finite-field minor',yes,'size',r,'theorem' if yes else 'inconclusive','total',round(time.monotonic()-start,2),flush=True)
 return yes
if __name__=='__main__':
 run(*map(int,sys.argv[1:]))
