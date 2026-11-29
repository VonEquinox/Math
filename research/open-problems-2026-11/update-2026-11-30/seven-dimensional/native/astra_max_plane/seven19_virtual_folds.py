"""Context lifting from an actual assigned original row that is absent on a Boolean diagonal.
A virtual edge is not a full additional cut in the original graph. Two virtual contexts may remove the same row.
"""
from functools import lru_cache
from itertools import combinations
from seven19_seed_price_replay import E,CUT,cube
def contexts(G,S):
 return sorted(set(G)|{e for e in E if any((h&(cube^CUT[e]))==0 for h in S)})
@lru_cache(None)
def arrangement(di):
 from seven19_grid_twofold_checker import blocks,maskclass
 b=blocks(di);assert len(b)==7
 p,q=next(z for z in b if len(z)==2);r=[z[0]for z in b]
 M=set()
 for a,b in combinations(r,2):
  const=0;D={}
  for s in range(1,128):
   dp=(s>>q&1)-(s>>p&1);rhs=1-(s>>a&1)-(s>>b&1)
   if not dp:
    if not rhs:const|=1<<s
    continue
   t=rhs*dp;D[t]=D.get(t,0)|(1<<s)
  M.add(const);M.update(const|h for h in D.values())
 assert all(h&di in maskclass(di)for h in M)
 return M
