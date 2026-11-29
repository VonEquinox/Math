"""Exact coplanarity input for testing the extremal K5,6 section of a four-polytope (icosidodecahedral 30-vertex side)."""
from refined_cnf import *
from reflection_search import vs,G
from construct_ico import cross,diff,dot
from collections import Counter
def gen():
 E=list(combinations(range(30),2));C=set();planes=set();width=0
 for i,j,k in combinations(range(30),3):
  a=cross(diff(vs[j],vs[i]),diff(vs[k],vs[i]));assert any(v!=O for v in a);p=tuple(h for h in range(30)if dot(a,diff(vs[h],vs[i]))==O);planes.add(p);C.update(combinations(p,4))
 stats=Counter(map(len,planes));print('coplanar quadruples',len(C),'planes by size',dict(sorted(stats.items())),'max',max(stats),flush=True)
 p='/tmp/ico_grid.dat';
 with open(p,'w')as f:
  print(len(C),file=f)
  for z in sorted(C):print(*z,file=f)
if __name__=='__main__':gen()
