"""Exact finite template proof of the universal twofold alphabet. Further optionally verify the theorem on labelled cut graphs."""
from itertools import combinations,product
from collections import Counter
from functools import lru_cache
import numpy as np,sys
from seven19_expand_twofold import extreme
from seven19_grid_twofold_checker import blocks,maskclass,grid,X,CUT,E,cube
def forms(e,f):
 d=(cube^CUT[e])&(cube^CUT[f]);V=blocks(d);he=[v[0]for v in V];extra=[(i,p[0])for p in V for i in p[1:]];C={}
 for x,y in combinations(he,2):
  for pair in product(range(-4,5),repeat=2):
   c=[0]*8;c[x]+=2;c[y]+=2
   for (i,j),k in zip(extra,pair):c[i]+=k;c[j]-=k
   h=int.from_bytes(np.packbits(X@c==2,bitorder="little").tobytes(),'little')
   if h in CUT.values()or not extreme(h):continue
   if h in C:assert C[h]==tuple(c)
   C[h]=tuple(c)
 return Counter(tuple(sorted(a for a in c if a))for c in C.values())
def main(*graphs):
 dis=forms((0,1),(2,3));adj=forms((0,1),(1,2))
 print('in twice-normalization, two disjoint edges:',dict(dis));print('one three-label block:',dict(adj))
 forms0={(-4,-2,2,2,2,4),(-4,2,2,2,2),(-2,-2,2,2,4),(-2,-2,2,2,2,2),(-2,2,2,2),(-1,-1,1,1,2,2),(-1,1,1,1,2),(1,1,1,1)}
 assert set(dis)|set(adj)==forms0 and sum(dis.values())==201 and sum(adj.values())==135
 for g in graphs:
  g=int(g);G=[e for j,e in enumerate(E)if g>>j&1];D=[cube^CUT[e]for e in G];C=Counter()
  for u,v in combinations(D,2):
   f=u&v;ma=maskclass(f)
   for h in grid(f):
    if h not in CUT.values()and extreme(h)and all((h&d)not in maskclass(d)for d in D):C[h]+=1
  print('all silent maximal suppliers',g,'capacities',dict(sorted(Counter(C.values()).items())),flush=True);assert not C or max(C.values())<=6
if __name__=='__main__':main(*sys.argv[1:])
