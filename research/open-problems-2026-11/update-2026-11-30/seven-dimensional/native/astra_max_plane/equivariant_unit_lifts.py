#!/usr/bin/env python3
"""Produce small, exact modular certificates that a symmetric optimal one-defect cover exists eventually."""
from math import lcm,gcd,comb
import sys,itertools,json
from pathlib import Path
import numpy as np
from one_excess_symmetry import norm
from star_cover_witness import solve_mod
def lift(n,cycles,r,d,M0,mod0):
 # E is the first four labels; g=0 stays a permitted binary label in the entire family.
 N=1<<n;full=2*N-1;E=15;G=[]
 for powers in itertools.product(*(range(len(S))for S in cycles)):
  g=list(range(n+1))
  for c,h in zip(cycles,powers):
   for i,v in enumerate(c):g[v]=c[(i+h)%len(c)]
  G.append(g)
 M=len(G);assert all(g[0]==0 for g in G)
 def pm(z,g):
  y=sum(1<<g[i]for i in range(n+1)if z>>i&1);return y if y<N else full^y
 points=set(range(1,N));roworbs=[]
 while points:r0=min(points);O={pm(r0,g)for g in G};points-=O;roworbs.append((r0,M//len(O)))
 rows=[p for p,h in roworbs if h>1];mods=[h for p,h in roworbs if h>1]+[M];q=np.array([M//h for h in mods],dtype='int64')
 normal=set(norm(n,0));nonfree=[]
 while normal:
  c=min(normal);O={tuple(c[i]for i in g)for g in G};normal-=O
  if len(O)<M:nonfree.append(sorted(O))
 D=np.array([[sum(sum(c[i]for i in range(n)if s>>i&1)==1 for c in O)for O in nonfree]for s in rows]+[[len(O)for O in nonfree]],dtype='int64')
 A=(q[:,None]*D)%M;pk=[]
 for p in range(2,M+1):
  if M%p or any(p%z==0 for z in range(2,int(p**.5)+1)):continue
  m=p
  while M%(p*m)==0:m*=p
  pk.append((p,m))
 res=[]
 for t in range(M):
  k=r+t*d;m=M0+t*mod0;b=np.array([k+int(z==E)for z in rows]+[m]);B=q*b%M;crt=np.zeros(len(nonfree),dtype='int64');l=1
  try:
   for p,v in pk:
    x=solve_mod(A%v,B%v,p,v);crt+=l*((x-crt)*pow(l,-1,v)%v);l*=v
  except AssertionError:
   print('no',n,cycles,k%M,m%M,flush=True);continue
  assert not np.any((A@crt-B)%M);C=[{'normal':O[0],'x':int(c)}for O,c in zip(nonfree,crt)if c]
  res.append(dict(k=k,count=m,nonfree=C));print('yes',n,cycles,k%M,m%M,len(C),flush=True)
 return dict(n=n,cycles=cycles,base=r,period=d,first_m=M0,m_step=mod0,cases=res)
if __name__=='__main__':
 for n,cs,r,d,m,ms in [(7,[[1,2,3],[4,5,6]],113,140,293,363),(7,[[1,2,3]],113,140,293,363),(8,[[1,2,3],[4,5,6,7,8]],39,280,106,761),(8,[[4,5,6,7,8]],39,280,106,761)]:
  z=lift(n,cs,r,d,m,ms);M=len(cs[0])*(len(cs[1])if len(cs)>1 else 1)
  (Path(__file__).parent/'certificate_examples'/('equivariant_%d_%d.json'%(n,M))).write_text(json.dumps(z,separators=(',',':'))+'\n')
