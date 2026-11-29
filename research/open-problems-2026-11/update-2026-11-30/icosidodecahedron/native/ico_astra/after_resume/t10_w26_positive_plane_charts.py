"""Exact universal pure-sign planar residual classes on five labelled slots."""
from real_rays import H,P
from native_graph_k5_planar_truecircuits import rec
from itertools import permutations,combinations,chain
from collections import Counter
import json
perm=tuple(permutations(range(5)))
T0={}
def mk(a):
 ax=[];sig=[];G=[]
 for i,(u,v)in enumerate(a):
  G.append(sum(1<<j for j in range(len(ax),len(ax)+u+v)))
  ax.extend([i]*(u+v));sig.extend([1]*u+[-1]*v)
 C=[]
 for i,j,k in combinations(range(5),3):
  if len({ax[i],ax[j],ax[k]})!=3:continue
  if sig[i]==sig[k]!=sig[j]:
   C.append((1<<i)|(1<<j)|(1<<k))
 return G,C
def trans(m,g):return sum(1<<g[i]for i in range(5)if m>>i&1)
for k in range(3,6):
 for a in rec(k,5):
  if any(u*v for u,v in a):continue
  g,h=mk(a)
  if len(h)<3:continue
  p=min((tuple(sorted(trans(c,p)for c in g)),tuple(sorted(trans(c,p)for c in h)))for p in perm)
  T0[p]=a
C=Counter()
for (g,h),a in sorted(T0.items()):
 C[len(h),tuple(sorted(t.bit_count()for t in g))]+=1
 print('5 slots',len(h),'atlas example',g,h,a,flush=True)
print('pure-sign planar positive triple literal atlas',dict(C),flush=True)
(P/'t10_w26_five_plane_charts.json').write_text(json.dumps([[g,h]for g,h in sorted(T0)],separators=(',',':'))+'\n')
