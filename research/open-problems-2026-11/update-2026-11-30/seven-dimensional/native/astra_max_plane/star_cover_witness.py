#!/usr/bin/env python3
"""Construct an optimal eventual star cover, with binary multiplicities and raw real normals.
Exact for any returned witness: the semigroup lower bound always holds. Small k can fail positivity.
Complexity polynomial in the explicit 2^n vertex count and log k, apart from the optional coin query's lattice L=exp(O(n))."""
import numpy as np
from math import comb,gcd,lcm
from fractions import Fraction as F
from functools import lru_cache
from cover_residue_semigroup import parameters,apery
def profile(n):
 N=1<<n
 cols=[]
 for A in range(1,N):
  s=A.bit_count()
  for i in range(n):
   if not A>>i&1:continue
   for t in range(2,s):cols.append((A,i,t))
 return cols
def zeta(data,sign=1):
 n=(len(data)-1).bit_length();v=data.copy()
 for i in range(n):
  u=1<<i;v.reshape(-1,2*u,*data.shape[1:])[:,u:]+=sign*v.reshape(-1,2*u,*data.shape[1:])[:,:u]
 return v
def superset_inv(vals):
 v=list(vals);n=(len(v)-1).bit_length()
 for i in range(n):
  for a in range(1,len(v)):
   if not (a>>i&1):v[a]-=v[a|(1<<i)]
 return v
def solve_mod(A,b,p,m):
 """Rows may have different divisibility levels after a common modulus is chosen. All numbers here <= n^2."""
 rows,cols=A.shape; x=np.zeros(cols,dtype=np.int64)
 if not rows or not cols or m==1:
  assert not any(int(y)%m for y in b);return x
 A=A.copy()%m;b=b.copy()%m
 # Eliminate unit pivots without recursion on each row. Unused variables are zero unless higher p-adic levels need them.
 cur=0;pivs=[];free=np.ones(cols,dtype=bool)
 while cur<rows:
  f=np.flatnonzero(free)
  if not len(f):break
  rr,cc=np.where(A[cur:,f]%p!=0)
  if not len(rr):break
  i=cur+int(rr[0]);j=int(f[cc[0]]);A[[cur,i]]=A[[i,cur]];b[[cur,i]]=b[[i,cur]]
  inv=pow(int(A[cur,j]),-1,m);A[cur]=A[cur]*inv%m;b[cur]=b[cur]*inv%m
  if cur+1<rows:
   z=A[cur+1:,j].copy()
   A[cur+1:]=(A[cur+1:]-z[:,None]*A[cur])%m;b[cur+1:]=(b[cur+1:]-z*b[cur])%m
  free[j]=False;pivs.append(j);cur+=1
 f=np.flatnonzero(free)
 if cur<rows:
  assert np.all(b[cur:]%p==0) and np.all(A[cur:,f]%p==0)
  if len(f):x[f]=solve_mod(A[cur:,f]//p,b[cur:]//p,p,m//p)
  else:assert np.all(b[cur:]==0)
 for i,j in reversed(list(enumerate(pivs))):x[j]=(b[i]-A[i]@x)%m
 return x
def build(n,k):
 if not 1<=n<=14:raise ValueError('the simple in-memory implementation is intended for small n')
 L,H,q=parameters(n);cs=sorted({L//x for x in q});D=apery(cs);target=-(-k*H.numerator//H.denominator);sl=int(L*(target-k*H))
 if sl<D[sl%min(cs)]:sl+=L;target+=1
 # Decompose into nonnegative coins by backward Apéry descent. Record excess on one fixed native vertex of each size.
 e=[0]*(1<<n);a=min(cs);r=sl%a;coins=[a]*((sl-D[r])//a)
 while r:
  c=next(c for c in cs if D[(r-c)%a]+c==D[r]);coins.append(c);r=(r-c)%a
 for c in coins:s=next(i for i,x in enumerate(q,1)if L//x==c);e[(1<<s)-1]+=1
 N=1<<n;t=np.array([s.bit_count() for s in range(N)],dtype=np.int64);y=np.array([0]+[k+v for v in e[1:]],dtype=object);Y=zeta(y,-1);cols=profile(n)
 mats=np.empty((N,len(cols)),dtype=np.int64);masks=np.arange(N,dtype=np.int64)
 for j,(A,i,tau) in enumerate(cols):
  hit=(t[np.bitwise_and(masks,A)]-tau*((masks>>i)&1)==1);mats[:,j]=zeta(hit.astype(np.int64),-1)
 xx=np.zeros(len(cols),dtype=object);prod=1
 for p in range(2,n+1):
  if any(p%i==0 for i in range(2,int(p**.5)+1)):continue
  m=p
  while m*p<=n:m*=p
  idx=np.flatnonzero((t>0)&(t%p==0));fac=np.array([m//gcd(m,int(t[i]))for i in idx],dtype=np.int64);A=(mats[idx]*fac[:,None])%m;b=np.array([int(Y[i])%m for i in idx],dtype=np.int64)*fac%m
  v=solve_mod(A,b,p,m);assert not np.any((A@v-b)%m)
  for j in range(len(cols)):xx[j]+=prod*((int(v[j])-xx[j])*pow(prod,-1,m)%m)
  prod*=m
 assert prod==L
 adj=[int(x) for x in Y]
 for j,a0 in enumerate(xx):
  if a0:
   for i,v in enumerate(mats[:,j]):adj[i]-=int(v)*int(a0)
 for s in range(1,N):
  size=int(t[s]);assert adj[s]%size==0;adj[s]=adj[s]//size*(-1)**(size-1)
 binx=superset_inv(adj);res=[]
 for A in range(1,N):
  if binx[A]<0:return dict(status='signed-only',n=n,k=k,negative_binary_mass=-sum(min(0,x)for x in binx[1:]))
  if binx[A]:res.append((A,-1,0,int(binx[A])))
 res+=[(A,i,tau,int(x))for(A,i,tau),x in zip(cols,xx)if x]
 cov=[0]*N;out=[]
 for A,i,tau,ct in res:
  c=[int(A>>j&1)-tau*(j==i)for j in range(n)];out.append(dict(normal=c,multiplicity=ct))
  for s in range(1,N):
   if sum(c[j]for j in range(n)if s>>j&1)==1:cov[s]+=ct
 assert cov==y.tolist() and sum(ct for *_,ct in res)==target
 return dict(n=n,k=k,status='optimal',size=target,lp=str(k*H),excess=e,star_normals=out)
if __name__=='__main__':
 import sys,json
 if len(sys.argv)!=3:raise SystemExit('usage: python star_cover_witness.py n k')
 print(json.dumps(build(*map(int,sys.argv[1:])),separators=(',',':')))
