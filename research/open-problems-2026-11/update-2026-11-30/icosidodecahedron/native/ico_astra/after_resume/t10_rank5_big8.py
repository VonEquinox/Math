"""All real rank-five native slopes, with actual zero support (incl all
open cells), one base and a positive 2×3 grid of six pair profiles.
Exhaust the necessary layouts for ≥8 true native columns."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from t10_grid_terminal import orders
import json
P=Path(__file__).resolve().parent
L=[];T=Counter()
for ident,(E,Z,meta) in enumerate(json.loads((P/'rank5_all_real_graph_zeros.json').read_text())):
 d=Counter(x for e in E for x in e);N=sorted(x for x,n in d.items()if n>=2)
 assert len(N)<=14
 for k in (4,5,6,7):
  for s in combinations(N,k):
   p=set(s);M=sum(1<<j for j,(x,y)in enumerate(E)if x in p and y in p)
   c=M.bit_count();assert c<=k+(0 if k<=5 else 2)
   if c+7-k<8:continue
   assert k>=6
   w=min(v[-1]for v in meta)
   for b in s:
    zz=tuple(sorted(Z[v]for v in s if v!=b));ord0=orders(zz,2,3)
    T[k,w,'all']+=1
    if ord0:
     T[k,w,'raw true geometry']+=1
     L.append((ident,b,s,M,list(ord0)))
print('whole true rank-five 2x3 pair footprints for eight or more columns',dict(T),'pass',len(L),flush=True)
(P/'t10_rank5_grid8_cases.json').write_text(json.dumps(L,separators=(',',':'))+'\n')
