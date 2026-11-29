"""Arbitrary number N of projective signs: center all squared labels to mean 1,
and divide the white response by ∏ sqrt(1−4t_i). The remaining Fourier blocks
are indexed by T with |T|≡N−D mod 2 and bound M_j=(D−N+j)/2."""
from itertools import combinations
from math import comb
import numpy as np,random,sys,time
from four_catalan_third import compact_full
from centered_mod_nullity import rank
def shgen(w,C,cur=()):
 if not w:yield cur;return
 for i in range(1+C//w[0]):yield from shgen(w[1:],C-i*w[0],cur+(i,))
def mat(N,k,D,p,ns,per,seed=823549):
 L=k-1;cap=min(L,(D-N)//2) if (N-D)%2==0 else L;assert cap>=0 and p>max(k,N)
 ws=tuple(range(2,N+1));sh=sorted(shgen(ws,cap),key=lambda x:(sum(i*j for i,j in zip(ws,x)),x));sh=np.array(sh,np.int32);wt=sh@np.array(ws,np.int32)
 needs=[]
 for j in range((N-D)%2,N+1,2):
  if not j:continue
  bound=(D-N+j)//2
  for T in combinations(range(N),j):
   m=sum(1<<i for i in T)
   needs += [(m,l) for l in range(max(0,bound+1),L+1)]
 per=per or len(needs);assert 0<per<=len(needs);D0={l:np.where(wt<=l,l-wt,k) for _,l in needs};n=len(wt)
 A=np.empty((ns*per,n),np.uint8);rng=random.Random(seed);choose=random.Random(seed+27)
 co=np.array([1]+[-2*(comb(2*i-2,i-1)//i)%p for i in range(1,k)],np.int32);jr=0
 print('all-label chart N,k,D,cap,p,ns,per/full,size',N,k,D,cap,p,ns,per,len(needs),A.shape,flush=True)
 for step in range(ns):
  v=[rng.randrange(p)for _ in range(N-1)];v.append(-sum(v)%p);e=[1]+[0]*N
  for x in v:
   for j in reversed(range(1,N+1)):e[j]=(e[j]+x*e[j-1])%p
  val=np.ones(n,np.int32)
  for j,x in enumerate(e[2:]):val=val*np.array([pow(x,t,p)for t in range(1+cap//(j+2))],np.int32)[sh[:,j]]%p
  h0=np.zeros(k+1,np.int32);h0[0]=1;H={0:h0};s0=[co*np.array([pow(x,t,p)for t in range(k)],np.int32)%p for x in v]
  def h(s):
   if s not in H:
    b=s&-s;H[s]=np.append(np.convolve(h(s^b)[:k],s0[b.bit_length()-1])[:k]%p,np.int32(0))
   return H[s]
  for m,l in (needs if per==len(needs)else choose.sample(needs,per)):
   A[jr]=val*h(m)[D0[l]]%p;jr+=1
 return A
def run(N,k,D,p,ns,per):
 start=time.monotonic();A=mat(N,k,D,p,ns,per);n=A.shape[1];print('generated',round(time.monotonic()-start,1),flush=True)
 r=rank(A,p);print('N,k,D finite-field rank,cols,upper nullity,time',N,k,D,r,n,n-r,round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
