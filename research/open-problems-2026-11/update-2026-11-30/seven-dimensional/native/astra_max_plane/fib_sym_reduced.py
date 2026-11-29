"""Heuristic Gauss reduction for only undetermined finite witnesses; arithmetic acceptance via the integer layer equations."""
from fib_sym_balance import init,out,R
from math import comb,sqrt
import sys,random
import numpy as np
def solve(N):
 K,v,C,l,h=init(N);n=len(C);m=N-2; rng=random.Random(713*N)
 W=[1]+[3*comb(m,s)for s in range(2,m+1)];cw=[[b*w for b,w in zip(B,W)]for B in C];W=np.array(W,dtype=float)
 # integer basis vectors remain in the reflection kernel under each operation
 state=list(zip(C,cw));rel=lambda x:[a*w for a,w in zip(x,W)]
 def eu(B):
  return sum(x*x for x in B)
 E=[(eu(b),a,b)for a,b in state]
 for passes in range(40):
  E.sort(key=lambda r:r[0]);nb=0
  for i in range(n):
   ni,a,b=E[i]
   for (nj,c,d) in reversed(E[:i]):
    p=sum(s*t for s,t in zip(b,d))
    if 2*abs(p)<=nj:continue
    q=(p+nj//2)//nj; a=[s-q*t for s,t in zip(a,c)];b=[s-q*t for s,t in zip(b,d)];ni=eu(b);nb+=1
   E[i]=ni,a,b
  if not nb:break
 A=np.array([e[1]for e in E],dtype=float);F=np.array([e[2]for e in E],dtype=float);mx=np.max(np.abs(F));QQ,RR=np.linalg.qr((F/mx).T,mode='reduced')
 rr=np.array([float(hs-y)*w/mx for hs,y,w in zip(h,v,W)]); g=QQ.T@rr
 def produce(z):
  Z=list(v)
  for q,e in zip(z,E):
   if q:
    for ii,b in enumerate(e[1]):Z[ii]+=q*b
  return Z
 best=1e100;bestz=None
 for trial in range(1+min(50000,200000//n)):
  y=list(g);z=[0]*n
  for j in reversed(range(n)):
   x=y[j]/RR[j,j]; r=round(x)
   if trial and rng.random()<min(.5,1.5*abs(r-x)) and rng.random()<.40:r+=1 if x>r else -1
   z[j]=r
   for i in range(j):y[i]-=RR[i,j]*r
  Z=produce(z);neg=max(float(-a/b)for a,b in zip(Z,h))
  if neg<best:best=neg;bestz=z
  if min(Z)>=0:print('hit',N,'trial',trial,'pass',passes,flush=True);return out(N,K,Z,'weighted_gauss_nearest')
 print('miss',N,'min ratio',-best,'pass',passes,flush=True);return False
if __name__=='__main__':
 for N in map(int,sys.argv[1:]):
  if not(R/('fib_sym_first_N%03d.json'%N)).exists():solve(N)
