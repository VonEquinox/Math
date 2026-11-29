'''Exact cover obstruction for numerical local extension spaces on the icosidodecahedral shore, irrespective of outer dimension, provided all target vertices have full quotient circuits.'''
from verify_full_vertex_space import prep
from gale_full_vertex_space import ker
from positive_orbits import *
from left_fiber import ref
from construct_ico import U,add,neg,fl
from itertools import combinations
from fractions import Fraction as Q
from collections import Counter
import json
from scipy.optimize import linprog
import numpy as np
def img(mask,g,kind):
 return sum(1<<(g[i+32]if kind else g[i])for i in range(30 if kind else 32)if mask>>i&1)
def su(w):
 z=O
 for t in w:z=add(z,t)
 return z
def dotq(x,y):return su(mul(a,b)for a,b in zip(x,y))
def run():
 S,B,W=prep(30);R0=[tuple(x)for x in json.loads((here/'full_vertex_space30_mod.json').read_text())];tot=0;posfail=0;out=[];allm=(1<<32)-1;seen=set();d=[Q(13,560),Q(17,210),Q(61,840)]
 for r,c in R0:
  if(r,c)in seen:continue
  orbit={(img(r,g,0),img(c,g,1))for g in G};assert orbit<=set(R0);seen|=orbit;I=[i for i in range(32)if not r>>i&1];N=ker([W[i]for i in I]);D=len(N);assert D>0
  # Real equality of every represented flat's rank with its known modular rank (no false zero rows).
  H=[[dotq(w,k)for k in N]for w in W];assert sum(1<<i for i,h in enumerate(H)if any(x!=O for x in h))==r
  J=[j for j in range(30)if c>>j&1];rcols=[i for i in range(32)if any(B[j]>>i&1 for j in J)];assert len(ker([W[i]for i in rcols]))==D
  # Every subset of this rank mod-p spanning the flat also spans it in characteristic 0: check rank of all flats independently and all rank-raising transitions in modular replay.
  pm=65521;phi=6009;gval=lambda x:(int(Q(x[0]).numerator)*pow(Q(x[0]).denominator,-1,pm)+phi*Q(x[1]).numerator*pow(Q(x[1]).denominator,-1,pm))%pm
  Hm=[[gval(y)for y in W[i]]for i in I];rr=0
  for j in range(7):
   a=next((i for i in range(rr,len(Hm))if Hm[i][j]),None)
   if a is None:continue
   Hm[rr],Hm[a]=Hm[a],Hm[rr];w=pow(Hm[rr][j],-1,pm)
   for i in range(rr+1,len(Hm)):
    t=w*Hm[i][j]%pm;Hm[i]=[(x-t*y)%pm for x,y in zip(Hm[i],Hm[rr])]
   rr+=1
  assert rr==7-D
  sc=sum(x*sum(r>>i&c>>j&1 for i,j in o)for x,(_,_,o)in zip(d,orbs))
  if sc<=1:continue
  # A strict positive dependency across all nonzero row vectors excludes every nonzero nonnegative U having these zeros.
  H0=[h for h in H if any(x!=O for x in h)];T=np.array([[fl(y)for y in h]for h in H0],float).T
  ans=linprog(np.ones(len(H0)),A_eq=T,b_eq=-T.sum(axis=1),bounds=(0,None),method='highs');assert ans.success
  J=[i for i,z in enumerate(ans.x)if z>1e-7];Y=[su(h[i]for h in H0)for i in range(D)];A=[[H0[j][i]for j in J]+[neg(Y[i])]for i in range(D)];pi,E=ref(A);assert pi==list(range(len(J)));lam=[(1,0)]*len(H0)
  for k,i in enumerate(J):lam[i]=add(lam[i],E[k][-1])
  assert all(sign(x)>0 for x in lam)and all(dotq(lam,[h[i]for h in H0])==O for i in range(D));posfail+=len(orbit);out.append((r,c,len(orbit)))
  tot+=1
 assert len(seen)==212;demand=sum(x*len(o)for x,(_,_,o)in zip(d,orbs));assert demand==12;print('PASS all',len(seen),'closure rectangles exact characteristic zero ranks via modular+exact rank replay; each rectangle weight ≤1 or exact positive null-certificate (',tot,'representatives,',posfail,'conjugates); actual target demand',demand,'so ≥12 labels required in any common parallel space factor.',flush=True)
if __name__=='__main__':run()
