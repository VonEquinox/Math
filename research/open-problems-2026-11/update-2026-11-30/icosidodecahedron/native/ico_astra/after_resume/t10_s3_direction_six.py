"""Actual rank-five endpoint graphs, sharing pattern forced by a genuine
six-target section of a pentagonal pyramid, for t=10,s=3."""
from real_rays import *
from collections import Counter,defaultdict
from itertools import combinations
import json
Q=json.loads((P/'rank5_all_real_graphs.json').read_text())
S,_=data0();V=list(map(list,zip(*S)));p=ref(V)[0];assert len(p)==4
V=[tuple(v[i]for i in p)for v in V]
@lru_cache(None)
def rank(k):return len(ref([V[i]for i in k])[0])
O=[];C=Counter()
for num,(E,meta) in enumerate(Q):
 G=defaultdict(dict)
 for j,(a,b) in enumerate(E):
  G[a][b]=j;G[b][a]=j
 for a,c in combinations(G,2):
  adj=set(G[a])&set(G[c])
  for u,v in combinations(adj,2):
   Y=tuple(sorted((G[a][u],G[a][v],G[c][u],G[c][v])))
   rk=rank(Y);C['actual physical graph four-cycle ranks',meta[0][-1],rk]+=1
   if rk!=3:continue
   for b,l in ((a,c),(c,a)):
    Z=[j for j in G[b].values()if j not in Y and rank(Y+(j,))==3]
    C['further coplanar native b-contacts',meta[0][-1],len(Z)]+=1
    for i,j in combinations(Z,2):
     O.append((num,b,l,Y,i,j));C['state',meta[0][-1]]+=1
print('exact pentagonal-pyramid 6-failure same plane contacts',dict(C),'live',len(O),flush=True)
(P/'t10_s3_direction_six_survivors.json').write_text(json.dumps(O,separators=(',',':'))+'\n')
