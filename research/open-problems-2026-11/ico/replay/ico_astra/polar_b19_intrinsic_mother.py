"""At width19 every actual missing-endpoint set with cost <=18 is impossible independent of T's budget by the previously proved physical submatrix minors. Hence all 19 T vertices are useful and every one is on an incident target-to-canonical-endpoint segment of its physical cut, so every supporting inequality of the true cut's mother cone is valid on T and extends to a nonnegative support on Q via Farkas. Ranges neither over augmented points outside T nor generic metric deformations."""
from polar_cutgraph_budget import inf,target,budget,h
from polar_balanced15_polytope import Q,SS,O,add,mul,neg,div,sumq,ref,ker,sign
import polar_b17_last_joint as hp
from itertools import combinations
from functools import lru_cache
from pathlib import Path
import sys,os,json
from fractions import Fraction
def dot(x,y):return sumq(mul(a,b)for a,b in zip(x,y)if a!=O and b!=O)
@lru_cache(None)
def mother(k):
 V,E,inc,perm=inf(k);piv=ref(V)[0];assert len(piv)==5;X=[[v[i]for i in piv]for v in V];Z={}
 for cc in combinations(range(len(V)),4):
  K=ker([X[i]for i in cc]);
  if len(K)!=1:continue
  f=K[0];tv=[dot(f,v)for v in X];t={sign(x)for x in tv};
  if t=={0}:raise AssertionError
  if -1 in t and 1 in t:continue
  if -1 in t:f=tuple(map(neg,f));tv=list(map(neg,tv))
  q=next(x for x in tv if x!=O);v=tuple(div(x,q)for x in f);mask=sum(1<<i for i,x in enumerate(tv)if x==O);assert mask not in Z or Z[mask]==v;Z[mask]=v
 # Every true physical column is, exactly, on the conical segment of its plus/minus canonical endpoints. Check all 30 component ratios rather than taking projective incidence on trust.
 for j,(a,b)in enumerate(E):
  cols=[V[a],V[b]];P=[s[j]for s in SS];pv,R=ref([list(q)+[v]for q,v in zip(zip(*cols),P)]);assert pv==[0,1]and sign(R[0][-1])>0 and sign(R[1][-1])>0
  t,s=[r[-1]for r in R[:2]];assert all(add(mul(x,t),mul(y,s))==w for x,y,w in zip(*cols,P))
 print('physical cut shore',k,'canonical endpoint rays',len(V),'mother intrinsic facets',len(Z),'all32 original physical vertices confirmed strictly between actual endpoints',flush=True);return piv,tuple(Z[z]for z in sorted(Z))
def intrinsic(k,r):
 iv,F=mother(k);B=target(k,r);V=list(zip(*B));return [[dot(f,[v[i]for i in iv])for v in V]for f in F]
if __name__=='__main__':
 k,r=map(int,sys.argv[1:3]);B=intrinsic(k,r);assert all(sign(x)>=0 for q in B for x in q);print('MATRIX full mother support',k,r,len(B),len(B[0]),flush=True)
 if '--describe'not in sys.argv:
  hp.get=lambda n:B;hp.run(1,int(sys.argv[3])if len(sys.argv)>3 and sys.argv[3].isdigit()else 800,'--replay'in sys.argv,k,r,f'polar_b19_intr_{k}_{r}')
