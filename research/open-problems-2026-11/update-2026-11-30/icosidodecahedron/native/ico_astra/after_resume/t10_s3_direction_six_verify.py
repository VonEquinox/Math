"""Independent geometry-first maximum-five audit.
Enumerate all physical native planes with at least six vertices via
exact homogeneous hyperplanes, before reading a single endpoint graph."""
from real_rays import *
from itertools import combinations
from collections import Counter,defaultdict
import json
S,_=data0();W0=[list(w)for w in zip(*S)]
# A different (last possible) exact 4-row coordinate basis.
p0=ref([list(reversed(w))for w in W0])[0]
p=[31-i for i in p0];assert len(p)==4
W=[tuple(w[i]for i in p)for w in W0]
def norm(v):
 j=next(x for x in v if x!=O);return tuple(div(x,j)for x in v)
N=set()
for J in combinations(range(30),3):
 a=ker([W[j]for j in J]);assert len(a)==1
 N.add(norm(a[0]))
F=set()
for a in N:
 t=tuple(j for j,w in enumerate(W)if sumq(mul(v,z)for v,z in zip(a,w))==O)
 if len(t)>=6:F.add(t)
print('all literal candidate supporting physical planes of ≥6 vertices',len(F),Counter(map(len,F)),flush=True)
Q=json.loads((P/'rank5_all_real_graphs.json').read_text());T=Counter();states=[]
for i,(E,meta) in enumerate(Q):
 for J in F:
  G=defaultdict(set)
  for j in J:
   a,b=E[j];G[a].add(b);G[b].add(a)
  for u,N in G.items():
   if len(N)<4:continue
   T[meta[0][-1],len(J),'root degree≥4']+=1
   if any(v!=u and len(N&M)>=2 for v,M in G.items()):states.append((i,J,u))
print('physical-plane-first degree and four-cycle audit',dict(T),'candidates',states,flush=True)
assert not states
print('PASS no common rank-three failure direction has six native vertices',flush=True)
