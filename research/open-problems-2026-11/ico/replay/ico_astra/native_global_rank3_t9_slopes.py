"""At t=9,s=3 the normalized dependency polytope has dimension five and, for
N>=24 vertices, all nine coordinate facets are genuine. A simplicial boundary
of its polar on nine vertices has at most 30 four-simplices. >=6 genuine
short circuits require >=6 additional four-simplices in a pulling. Equality
would make every short facet a 6-vertex bipyramid triangulated into TWO
4-simplices: their two exceptional vertices do not form an edge, precluding
a complete one-skeleton and contradicting the upper bound equality. Hence
N<=23; only the sixteen isolated true physical slopes of minimum20/22 remain.
For each, compute exact maximum complete targets attainable by k arbitrary
calibrated shapes spanning this SAME fixed physical four-dimensional space."""
from original_balanced_low_endpoint import run
from itertools import combinations
from collections import Counter
from pathlib import Path
import json
def ready():
 f=Path(__file__).resolve().parent/'nativeGraph/globalRank3T9slopeGraphs.json'
 if not f.exists():
  r,ids=run();f.write_text(json.dumps([{'i':i,'w':w,'E':E,'core':sorted(c)}for i,(b,w,v,E,c)in enumerate(r)],separators=(',',':')))
 return json.load(f.open())
def go():
 dd=ready()
 for v in (dd[0],dd[4]):
  E0=v['E'];R=v['core'];I={x:i for i,x in enumerate(R)};E=[(1<<I[a]|1<<I[b],j)for j,(a,b)in enumerate(E0)if a in I and b in I];N=len(R);cap=[0]*17;optimal=[None]*17
  for m in range(1<<N):
   k=m.bit_count();nu=sum(q&m==q for q,j in E)
   for t in range(k,17):
    val=min(30,nu+t-k)
    if val>cap[t]:cap[t]=val;optimal[t]=(m,nu)
  assert all(q>=k for k,q in enumerate(cap));print('independent fixed physical balanced4D slope class',v['w'],'canonical 2core vertices',N,'capacity(k=1..16) safe including single-col shapes',cap[1:],flush=True)
if __name__=='__main__':go()
