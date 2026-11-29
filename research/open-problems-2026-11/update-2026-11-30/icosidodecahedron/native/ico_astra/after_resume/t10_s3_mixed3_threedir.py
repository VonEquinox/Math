"""Remaining exactly-three true row groups: one shared three-slot mixed
axis, and an antipodal pure pair in the third group."""
from real_rays import *
from itertools import combinations
from collections import Counter
import json
EE=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
EO={tuple(e):i for i,e in enumerate(EE)}
S,_=data0();V=list(map(list,zip(*S)));p=ref(V)[0];V=[tuple(a[i]for i in p)for a in V]
@lru_cache(None)
def pure(X):
 for j in X:
  v,w=EE[j];P0={v}
  while True:
   n=len(P0)
   for a in X:
    if a==j:continue
    u,v=EE[a]
    if u in P0 or v in P0:P0|={u,v}
   if len(P0)==n:break
  if w not in P0:return False
 return len(ref([V[i]for i in X])[0])==3
Q=json.loads((P/'rank5_all_real_graphs.json').read_text())
T=Counter();out=[]
for k,(E,M) in enumerate(Q):
 if M[0][-1] not in (20,22):continue
 e=list(map(set,E));v=[w for w,c in Counter(r for a in E for r in a).items()if c>=2]
 for X0 in combinations(v,7):
  X=set(X0);Y=[j for j,a in enumerate(e)if a<=X]
  if len(Y)!=9:continue
  T['seven shared',M[0][-1]]+=1
  P2=[(i,EO[(b,a)])for i,(a,b) in enumerate(EE)if i<EO[(b,a)] and not {i,EO[(b,a)]}&set(Y)]
  if not P2:continue
  for b in X:
   for i,j in combinations(X-{b},2):
    h={b,i,j};r=X-h
    for a,c in combinations(r,2):
     y=h|{a,c};z=h|(r-{a,c})
     Y0={k for k in Y if e[k]<=y};Z0={k for k in Y if e[k]<=z}
     if Y0|Z0!=set(Y) or len(Y0)<4 or len(Z0)<4:continue
     T['both supports']+=1
     for y0 in combinations(sorted(Y0),4):
      z0=tuple(sorted(set(Y)-set(y0)))
      if not set(z0)<=Z0:continue
      if not pure(y0) or not pure(z0):continue
      T['both pure actual coplanar']+=1
      for a,c in P2:
       if len({w for i in (*Y,a,c)for w in EE[i]})!=6:continue
       out.append((k,b,(i,j),y0,z0,a,c));T['all nodes']+=1
print('two five-shape truly shared groups with a third pure pair',dict(T),'remain',len(out),flush=True)
(P/'t10_s3_mixed3_threedir_survivors.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
