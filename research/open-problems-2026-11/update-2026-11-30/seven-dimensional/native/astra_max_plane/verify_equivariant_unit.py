#!/usr/bin/env python3
"""Exact original-cut verifier of all positive modular orbit witnesses. No matrix libraries and no solver."""
import itertools,json
from math import factorial,comb
from fractions import Fraction as F
from pathlib import Path
R=Path(__file__).parent/'certificate_examples'
def proof(n,h):
 J=json.loads((R/('equivariant_%s_%s.json'%(n,h))).read_text());N=1<<n;full=2*N-1;cycles=J['cycles'];G=[];E=15
 for powers in itertools.product(*(range(len(a))for a in cycles)):
  p=list(range(n+1))
  for cycle,t in zip(cycles,powers):
   for i,j in enumerate(cycle):p[j]=cycle[(i+t)%len(cycle)]
  G.append(p)
 assert len(G)==h and all(p[0]==0 for p in G)
 def permask(s,p):
  v=sum(1<<p[i]for i in range(n+1)if s>>i&1);return v if v<N else v^full
 assert all(permask(E,p)==E for p in G)
 stab=[sum(permask(s,p)==s for p in G)for s in range(N)]
 expected=set(t for t in range(h) if h==5 or (J['base']+t*J['period'])%3==0);seen=set()
 H=sum(F(1,i)for i in range(1,n+1));wE=F(1,4*comb(n,4))
 for case in J['cases']:
  k,m=case['k'],case['count'];v,rem=divmod(k-J['base'],J['period']);assert rem==0 and v in expected and v not in seen;seen.add(v)
  assert m==k*H+wE
  y=[0]+[k+(s==E)for s in range(1,N)];total=m;seen0=set()
  for r in case['nonfree']:
   c=tuple(r['normal']);x=r['x'];assert len(c)==n+1 and all(type(a)is int and a<=1 for a in c)and c[0]in(0,1)and sum(c)==2 and type(x)is int and x>=0
   O={tuple(c[i]for i in p)for p in G};assert not(O&seen0)and len(O)<h;seen0|=O;total-=x*len(O)
   for z in O:
    for S in range(1,N):
     if sum(a for i,a in enumerate(z[:n])if S>>i&1)==1:y[S]-=x
  assert total%h==0 and all(y[s]%stab[s]==0 for s in range(1,N))
 assert seen==expected
 print('n=%d, group order %d: all %d eligible residue patterns pass at all %d original cuts.'%(n,h,len(seen),N-1))
if __name__=='__main__':
 for x in [(7,9),(8,15),(8,5)]:proof(*x)
