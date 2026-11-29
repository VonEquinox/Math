"""Centered PROJECTIVE sign-square slice. A fifth-root choice is not singled out.
Use the trivial block of the parity D (empty set or all five) as unknown, and
remove its known degree cutoff. All remaining Walsh blocks are 2- or 4-label subsets.
"""
from itertools import combinations
from math import comb
import sys,time,random,resource
import numpy as np
from four_catalan_third import compact_full
def make(k,D,p,ns,per,seed=1087824,disk_file=None):
 L=k-1;even=D%2==0;cap=min(L,D//2 if even else (D-5)//2)
 assert p>k and p<256 and p%2 and p%5 and all(p%d for d in range(2,int(p**.5)+1))
 if cap<0:raise ValueError('empty white jet')
 sh=[]
 for a in range(1+cap//2):
  for b in range(1+(cap-2*a)//3):
   for c in range(1+(cap-2*a-3*b)//4):
    for d in range(1+(cap-2*a-3*b-4*c)//5):sh.append((a,b,c,d))
 sh.sort(key=lambda v:(sum(i*a for i,a in zip((2,3,4,5),v)),v))
 sh=np.array(sh,dtype=np.int32);wt=sh@np.array([2,3,4,5],dtype=np.int32);w=np.arange(cap+1)
 idx={l:np.where(w<=l,l-w,k)for l in range(max(0,D//2-4),k)}
 needs=[]
 for m in (2,4):
  cutoff=(D-m)//2 if even else (D-5+m)//2
  for S in combinations(range(5),m):
   mask=sum(1<<i for i in S)
   needs.extend((mask,l)for l in range(max(0,cutoff+1),k))
 per=per or len(needs);assert 0<per<=len(needs)
 shape=(ns*per,len(sh));mat=np.empty(shape,dtype=np.uint8) if disk_file is None else None; stream=open(disk_file,'wb',buffering=1024*1024) if disk_file is not None else None; rng=random.Random(seed);choose=random.Random(seed+128)
 # (1-4t)^(-1/2) coefficients binomial(2j,j); +(1/2) coefficients -2 Catalan(j-1).
 coeff=np.array([1]+[(comb(2*j,j)if even else -2*(comb(2*j-2,j-1)//j))%p for j in range(1,k)],dtype=np.int32)
 print('white-capped centered all-five chart: k,D,p,cap,dirs,rows/dir,available,size,max-shell',k,D,p,cap,ns,per,len(needs),shape,np.bincount(wt).max(),flush=True)
 jrow=0
 for rep in range(ns):
  v=[rng.randrange(p)for _ in range(4)];v.append(-sum(v)%p);E=[1]+[0]*5
  for t in v:
   for i in reversed(range(1,6)):E[i]=(E[i]+t*E[i-1])%p
  assert E[1]==0
  val=np.ones(len(sh),dtype=np.int32)
  for i,e in enumerate(E[2:]):
   val=val*np.array([pow(e,t,p)for t in range(1+cap//(2+i))],dtype=np.int32)[sh[:,i]]%p
  H={0:np.array([int(i==0)for i in range(k)]+[0],dtype=np.int32)}
  base=[coeff*np.array([pow(t,i,p)for i in range(k)],dtype=np.int32)%p for t in v]
  def h(s):
   if s not in H:
    bit=s&-s;H[s]=np.append(np.convolve(h(s^bit)[:k],base[bit.bit_length()-1])[:k]%p,np.int32(0))
   return H[s]
  for s,l in (needs if per==len(needs) else choose.sample(needs,per)):
   row=(val*h(s)[idx[l][wt]]%p).astype(np.uint8)
   if stream is None:mat[jrow]=row
   else:stream.write(row.tobytes())
   jrow+=1
 assert shape[0]==jrow
 if stream is not None:stream.close();return shape
 return mat
def run(k,D,p,ns,per,seed=1087824):
 t=time.monotonic();A=make(k,D,p,ns,per,seed);print('generated seconds',round(time.monotonic()-t,2),flush=True)
 ok,r=compact_full(A,p)
 print('k,D,p',k,D,p,'full minor',ok,r,'time',round(time.monotonic()-t,2),'rss MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True)
 return ok,r
if __name__=='__main__':run(*map(int,sys.argv[1:]))
