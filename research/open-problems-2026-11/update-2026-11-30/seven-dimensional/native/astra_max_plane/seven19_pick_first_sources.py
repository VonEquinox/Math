"""Branch on the most constrained initial two-fresh-cut requirement (p=6) or one-fresh-cut requirement (p=7). Unselected physical responders need not be absent. Select only enough rows for designated directions, quotient by honest source set symmetry; never assume a symmetric solution. Positive trace direct generator includes nonmaximal actual wedges."""
from pathlib import Path
from itertools import combinations,permutations
from functools import lru_cache
from seven19_trigger_sources import gen,E
from seven19_seed_price_replay import CUT
from seven19_direct_fold_conflict import reject
import json,sys
def go(g,dep,dst):
 g=int(g);dep=int(dep);z=Path(dst);z.mkdir(exist_ok=True,parents=True);p=g.bit_count();assert p in(6,7);G=[q for j,q in enumerate(E)if g>>j&1];B=[CUT[e]for e in G];old,R=gen(G);T=sorted(R);given=8-p;Gset=set(G);A=[]
 for per in permutations(range(8)):
  if {tuple(sorted((per[a],per[b])))for a,b in G}!=Gset:continue
  m=[0]
  for i in range(7):m+=[v|1<<per[i]for v in m]
  A.append([min(x,255^x)for x in m])
 @lru_cache(None)
 def tr(h):return [sum(1<<m[i]for i in range(1,128)if h>>i&1)for m in A]
 def canonical(S):return min(tuple(sorted(t))for t in zip(*(tr(h)for h in S)))if S else tuple()
 frontier={()};end=set()
 for stage in range(dep):
  nxt=set();k=diag=0
  for S in sorted(frontier):
   bb=B+list(S);
   if reject(G,bb):diag+=1;continue
   missing=[]
   for j in range(p):
    demand=given-sum(R[h][0][j]>=0 for h in S)
    if demand<=0:continue
    V=[h for h in T if h not in S and R[h][0][j]>=0];qs=[]
    for h in combinations(V,demand):
     if not reject(G,bb+list(h)):qs.append(h)
    missing.append((len(qs),j,qs))
   if not missing:end.add(S);continue
   n,j,Q=min(missing);k+=n
   for h in Q:nxt.add(canonical(S+h))
  print(g,'stage',stage,'opening',len(frontier),'direct overlap',diag,'labelled append',k,'next',len(nxt),'early complete',len(end),flush=True);frontier=nxt
 for i,S in enumerate(sorted(end|frontier)):(z/f'{g}_{i}.json').write_text(json.dumps(dict(g=g,H=list(map(str,S))),separators=(',',':')))
if __name__=='__main__':go(*sys.argv[1:])
