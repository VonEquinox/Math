"""Independent literal cycle certificate for the final four-source small axis.
Enumerate all graph K_(2,2) as pairs of nonadjacent true endpoints with two
common neighbors, rather than by endpoint subsets. Every resulting physical
four-edge support has a bridge in the native K6 multi-graph."""
from itertools import combinations
from collections import Counter
from pathlib import Path
import json,os
P=Path(__file__).resolve().parent
H=Path(os.getenv('ICO_BASE',str(P.parent.parent/'verified_math_archive/research/open-problems-2026-11/ico/replay/ico_astra'))).resolve()
A=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];assert len({tuple(e)for e in A})==30
G=json.loads((P/'rank5_all_real_graphs.json').read_text());assert len(G)==103
X=Counter();F=set()
for E,M in G:
 G0={}
 for j,(u,v) in enumerate(E):G0.setdefault(u,dict())[v]=j;G0.setdefault(v,dict())[u]=j
 D=set()
 for u,v in combinations(G0,2):
  for a,b in combinations(set(G0[u])&set(G0[v]),2):
   I=tuple(sorted([G0[u][a],G0[u][b],G0[v][a],G0[v][b]]))
   assert len(set(I))==4
   D.add(I)
 for d in D:
  r=[(j,*A[j])for j in d];z=[]
  for j,u,v in r:
   p={u};s=[u]
   for a in s:
    for k,x,y in r:
     if k==j:continue
     if a==x and y not in p:p.add(y);s.append(y)
     if a==y and x not in p:p.add(x);s.append(x)
   if v not in p:z.append(j)
  assert z,(M,d,r)
  X[M[0][-1],len(z)]+=1;F.add(d)
print('all literal four cycles of physical shared endpoint model have a native K6 bridge',dict(X),'distinct global actual four-column masks',len(F),flush=True)
print('PASS final small-axis (6,3) obstruction independently by true graph common-neighbor census',flush=True)
