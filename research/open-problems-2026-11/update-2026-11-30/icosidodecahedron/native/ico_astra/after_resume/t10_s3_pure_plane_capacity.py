"""Strengthen each coplanar failure fiber if its row direction belongs
to three independent groups and hence is a pure individual K6 flow."""
from real_rays import *
from itertools import combinations
from collections import defaultdict,Counter
import json
E0=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
def cycle(J):
 for k in J:
  u,v=E0[k];X={u}
  while True:
   r=len(X)
   for e in J:
    if e==k:continue
    a,b=E0[e]
    if a in X or b in X:X|={a,b}
   if len(X)==r:break
  if v not in X:return False
 return True
Q=json.loads((P/'rank5_all_real_graphs.json').read_text())
Y={}
for E,M in Q:
 G=defaultdict(dict)
 for j,(a,b)in enumerate(E):G[a][b]=j;G[b][a]=j
 for a,b in combinations(G,2):
  for c,d in combinations(set(G[a])&set(G[b]),2):
   x=tuple(sorted((G[a][c],G[b][c],G[a][d],G[b][d])))
   Y.setdefault(x,set()).add(M[0][-1])
S,_=data0();V=list(map(list,zip(*S)));p=ref(V)[0];V=[[a[i]for i in p]for a in V]
C=Counter();surv=[]
for I,w in sorted(Y.items()):
 assert len(ref([V[i]for i in I])[0])==3
 C['four']+=1
 if cycle(I):C['four pure']+=1
 for j in range(30):
  if j in I or len(ref([V[i]for i in I+(j,)])[0])!=3:continue
  C['literal coplanar extra']+=1
  if cycle(I+(j,)):C['extra5 pure']+=1;surv.append((I,j,sorted(w)))
print('all original shared-endpoint physical squares; pure K6 completion',dict(C),'witnesses',surv[:10],flush=True)
(P/'t10_s3_pure_plane_capacity_candidates.json').write_text(json.dumps(surv,separators=(',',':'))+'\n')
