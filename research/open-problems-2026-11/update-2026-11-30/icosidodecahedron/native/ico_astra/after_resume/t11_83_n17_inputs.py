"""Exactly embedded small-axis triangle posts as actual S_j, not merely allowed rows."""
from q16_theta_ray_lift import actual
from real_rays import *
from original_eleven_cone_game import A
from itertools import combinations,product
import json
R0=actual()[0]
r=[sum(1<<i for i,v in enumerate(r)if v!=O)for r in R0]
u=json.loads((P/'q16_theta_ray_lift.json').read_text());basis=[]
for m,v in u['R']:
 x=0
 for i,y in enumerate(r):
  if m>>i&1:x|=y
 basis.append(x)
E=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];E={tuple(q):i for i,q in enumerate(E)}
triangles={tuple(sorted(q))for a,b,c in combinations(range(6),3)for q in product((E[a,b],E[b,a]),(E[a,c],E[c,a]),(E[b,c],E[c,b]))}
G=[];pure=[]
for j,I,F,l,h in u['L']:
 T={h}
 for V in F:T.add(sum(1<<i for i,(a,b)in enumerate(V)if (a,b)!=('0','0')))
 G.append(T)
assert len(triangles)==160 and len(G)==30
C=json.loads((P/'q16_raw_theta_circuits.json').read_text())
A=[list(map(int,s.split()))for s in (P/'q16_nearopt_support17.dat').read_text().splitlines()[1:] ]
T=[];A0=set()
for z,J in enumerate(A):
 E={t:[i for i,q in enumerate(J)if q==t]for t in J}
 for a,b,c in triangles:
  T0={tuple(sorted(v))for x,y,w in product(G[a],G[b],G[c])for v in product(E.get(x,[]),E.get(y,[]),E.get(w,[]))if len(set(v))==3}
  for v in sorted(T0):
   T.append((z,(a,b,c),v,J));A0.add(z)
print('literal q16 complete raw native-only anchor triples',len(T),'portfolios',len(A0),flush=True)
(P/'t11_83_n17_inputs.json').write_text(json.dumps(dict(R=basis,C=C,T=T),separators=(',',':'))+'\n')
