"""Enumerate all source-six/physical-eight candidate complexes, with eight physical points plus the forced antipodal pair. Plane side tables entirely in Z[phi]."""
from pathlib import Path
from itertools import combinations
from refined_cnf import *
from reflection_search import vs,G
from construct_ico import cross,diff,dot,neg
h=Path(__file__).resolve().parent;D=h/'nine_two_rich'
def prep():
 P={};tr=[]
 for a,b,c in combinations(range(30),3):
  n=cross(diff(vs[b],vs[a]),diff(vs[c],vs[a]));assert n!=(O,)*3;t=dot(n,vs[a]);ss=[sign(sub(t,dot(n,x)))for x in vs];z,p,m=[sum(1<<i for i,v in enumerate(ss)if v==e)for e in(0,1,-1)];P.setdefault(z,(len(P),p,m,[*n,neg(t)]));tr.append(P[z][0]);assert {p,m}==set(P[z][1:3]);
 with(D/'hexPhysical.in').open('w')as f:
  print(len(P),len(G),file=f)
  for z,(j,p,m,n)in P.items():print(z,p,m,*[y for x in n for y in x],file=f)
  print(*tr,file=f)
  for g in G:print(*g[32:],file=f)
  print(*(vs.index(tuple(neg(x)for x in v)) for v in vs),file=f)
if __name__=='__main__':prep()
