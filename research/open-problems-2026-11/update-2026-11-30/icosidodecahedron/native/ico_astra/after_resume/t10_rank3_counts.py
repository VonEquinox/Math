"""Exact necessary circuit demands: one actual calibrated label is a shared
endpoint in its rank-five physical balanced slope, whether it serves any
particular failure or not. Count short-circuit demand over ALL real graphs."""
from itertools import combinations
from collections import Counter,defaultdict
from pathlib import Path
import json
P=Path(__file__).resolve().parent
F=defaultdict(Counter)
for i,(E,M) in enumerate(json.loads((P/'rank5_all_real_graphs.json').read_text())):
 deg=Counter(x for e in E for x in e)
 w={v[2]for v in M};assert len(w)==1;w,=w
 V=sorted(v for v,n in deg.items()if n>=2)
 X={v:20 for v in V}
 for m in range(1,1<<len(V)):
  z=m.bit_count()
  if z>12:continue
  J={v for p,v in enumerate(V)if m>>p&1}
  c=sum(a in J and b in J for a,b in E)
  # using all |J| shared labels, the remaining shape count needed to
  # supply at least 11 is max(11-c,0).
  a=max(11-c,0)+z
  for v in J:X[v]=min(X[v],a)
 F[w].update(X.values())
print('rank3 common-slope calibrated shape count for ≥11 original failures, incl genuine shared base:',dict(F),flush=True)
(P/'t10_rank3_slope_demands.json').write_text(json.dumps({w:dict(d)for w,d in F.items()})+'\n')
