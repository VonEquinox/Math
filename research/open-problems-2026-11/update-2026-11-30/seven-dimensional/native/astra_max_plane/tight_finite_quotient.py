"""Finite group shortest path for eventual tight-coordinate optimum among all UNIT covers.
Standard integer diagonal prime-power reduction with full row transforms. Verified by independent raw signed witnesses.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb,gcd,lcm
from heapq import heappop,heappush
from pathlib import Path
import numpy as np,sys
from star_cover_witness import zeta,solve_mod
from two_tight_small import Check
from cover_residue_semigroup import parameters,apery
def quotient(n,u):
 N=(1<<n); checker=Check(n,u);Z=zeta(np.eye(N,dtype='int64'),-1); forms=[]
 for p,m,ids,fac,AA in checker.ps:
  A=AA.copy(); B=Z[ids]*fac[:,None]%m;h,w=A.shape
  used=0
  while h and w:
   v=1
   while v<m and not np.any(A%(v*p)):v*=p
   if v==m:break
   i,j=next((i,j)for i in range(h)for j in range(w) if A[i,j]%(v*p));A[[0,i]]=A[[i,0]];B[[0,i]]=B[[i,0]];A[:,[0,j]]=A[:,[j,0]]
   z=int(A[0,0])//v;inv=pow(z,-1,m);A[0]=A[0]*inv%m;B[0]=B[0]*inv%m; assert A[0,0]==v
   factors=A[1:,0]//v
   A[1:]=(A[1:]-factors[:,None]*A[0])%m;B[1:]=(B[1:]-factors[:,None]*B[0])%m
   if v>1:forms.append((v,B[0].tolist()))
   A=A[1:,1:];B=B[1:];h-=1;w-=1;used+=1
  for b in B:forms.append((m,b.tolist()))
 out=[]
 for mod,alpha in forms:
  d=gcd(mod,*alpha[1:])
  if d<mod:out.append((mod//d,tuple((x//d)%(mod//d)for x in alpha[1:])))
 mods=tuple(q for q,_ in out);vectors=[tuple(a[s-1] for q,a in out)for s in range(1,N)]
 return mods,vectors,checker
def affin(n,u,export=False):
 L,H,qs=parameters(n);N=1<<n;mods,vec,check=quotient(n,u)
 assert all(not any(sum(co for co,z in zip(a,[None]*len(a)))%q for q,a in [])for _ in [0])
 gen={}
 for s,v in enumerate(vec,1):
  if s&(s-1)==0 and s<(1<<u):continue
  c=L//qs[s.bit_count()-1]
  if v not in gen or c<gen[v][0]:gen[v]=(c,s)
 zero=tuple(0 for q in mods);dist={zero:0};prev={};Q=[(0,zero)]
 while Q:
  c,v=heappop(Q)
  if c!=dist[v]:continue
  for w,(d,s)in gen.items():
   z=tuple((a+b)%q for a,b,q in zip(v,w,mods));new=c+d
   if new<dist.get(z,10**12):dist[z]=new;prev[z]=(v,s);heappush(Q,(new,z))
 ones=tuple(sum(row)%q for row,q in zip(zip(*vec),mods));unrestricted=apery(sorted({L//q for q in qs}));best={};raw=[]
 for k in range(L):
  targ=tuple(-k*v%q for q,v in zip(mods,ones));z=dist[targ];sl=(-k*H*L)%L;assert sl.denominator==1;sl=int(sl);unmin=sl+(L if unrestricted[sl%min(L//q for q in qs)]>sl else 0);fr=c=0;S=targ;Y=[0]+[k]*(N-1);nonzero={}
  while S!=zero:
   S,s=prev[S];Y[s]+=1;nonzero[str(s)]=nonzero.get(str(s),0)+1
  assert check.fail(Y)==None
  assert (z-unmin)%L==0 and z>=unmin
  best[k]=(z-unmin)//L
  raw.append(dict(k=k,weighted_excess_numerator=z,excess=nonzero))
 print('n',n,'u',u,'moduli',mods,'graph states',len(dist),'extra',dict(Counter(best.values())),'failed residues',[k for k,v in best.items() if v],flush=True)
 if export:
  import json
  out=Path(__file__).parent/'certificate_examples'/('two_tight_signed_n%d_u%d.json'%(n,u));out.write_text(json.dumps(dict(n=n,axes=u,L=L,moduli=mods,residues=raw),separators=(',',':'))+'\n')
 return best,raw
if __name__=='__main__':
 for item in sys.argv[1:]:
  n,u=map(int,item.split(','));affin(n,u,True)
