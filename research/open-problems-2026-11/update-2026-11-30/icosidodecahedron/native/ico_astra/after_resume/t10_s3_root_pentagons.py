from real_rays import *
from collections import Counter,defaultdict
import json
S,_=data0();B={tuple(j for j,x in enumerate(r)if x==O)for r in S if sum(x==O for x in r)==5}
assert len(B)==12
Q=json.loads((P/'t10_s3_pure_plane_capacity_candidates.json').read_text())
assert {tuple(sorted(J+[j]))for J,j,a in Q}==B
O=Counter()
for E,meta in json.loads((P/'rank5_all_real_graphs.json').read_text()):
 G=defaultdict(set)
 for j,(a,b)in enumerate(E):G[a].add(j);G[b].add(j)
 for a,m in G.items():
  k=sum(len(m&set(b))>=3 for b in B)
  O[meta[0][-1],k]+=1
print('t10,s3 true root eligible three pure pentagonal receivers',dict(O),flush=True)
