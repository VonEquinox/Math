"""Physical endpoint four-cycle possibilities when a singleton K6 defect
forces one common actual source-sink flow. No geometric factor proof assumed."""
from replay_common import *
import json
E0=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
Q=json.loads((FROZEN/'rank5_all_real_graphs.json').read_text())
Y=defaultdict(set)
for p,(E,M)in enumerate(Q):
 G=defaultdict(dict)
 for j,(a,b)in enumerate(E):G[a][b]=j;G[b][a]=j
 for a,b in combinations(G,2):
  for c,d in combinations(set(G[a])&set(G[b]),2):
   x=tuple(sorted((G[a][c],G[b][c],G[a][d],G[b][d])))
   Y[x].update((p,w)for w in (a,b,c,d))
C=Counter();D={}
for J,T in sorted(Y.items()):
 d=Counter(v for j in J for v in E0[j])
 C[tuple(sorted(d.values()))]+=1
 if len(d)==5 and sorted(d.values())==[1,1,2,2,2]:
  u,v=sorted(j for j in d if d[j]==1)
  C['path']+=1
  D[J]=(u,v,T)
print('physical 4-cycle K6 degrees and path possibilities:',dict(C),flush=True)
print('first path',next(iter(D.items()),None))
