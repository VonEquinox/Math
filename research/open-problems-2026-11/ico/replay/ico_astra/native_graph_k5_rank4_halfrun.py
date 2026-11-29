"""Exact coefficient point a_i=1, not just one unguarded marginal case. Reuse sound rank-one private/half capacity tests at fully fixed actual slips."""
from native_graph_k5_rank4_geometry import *
from math import lcm
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import sys
p=Path(__file__).resolve().parent;t=p/'nativeGraph';T=Y;X0=[[tuple(int(v)for v in mul((lcm(*(Fraction(a).denominator for x in r for a in x)),0),z))for z in r]for r in T];P={30*i+j for i in range(22)for j in range(30)if X0[i][j]!=O};Q=[];W=[i for i,g in enumerate([j for j in range(24)if j not in H])if g in Q0];assert len(W)==12;A0=next(v for f in t.glob('K5branches[01].json')for i,v in json.load(f.open()).items()if int(i)==0);sizes=[sum(1<<j for j,z in enumerate(S[h])if z!=O)for h in H]
for e,f in combinations(sorted(P),2):
 i,j=divmod(e,30);a,b=divmod(f,30)
 if i==a or j==b or 30*i+b not in P or 30*a+j not in P:continue
 x=mul(X0[i][j],X0[a][b]);y=mul(X0[a][j],X0[i][b]);q=[int(sign(sub(x,mul((v,0),y)))>0)*15 for v in (1,2,4)]
 if q[0]:Q.append((e,f,*q))
pa=t/'K5rank4Pair.dat'
with pa.open('w')as f:
 print(22,30,12,len(Q),*sizes,file=f)
 for i,q in enumerate(X0):
  z=sum(1<<j for j,s in enumerate(q)if s!=O);print(W.index(i)if i in W else -1,z,z,file=f)
 for q in Q:print(*q,file=f)
 print(1,file=f);print(0,len(A0),*(30*i+j for i,j in A0),file=f)
print('rank4 singlepoint masks printed from all nonzero native cell pairs',len(Q),str(pa.name),flush=True)
