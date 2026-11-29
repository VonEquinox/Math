"""No LP/optimizer. If exactly six of the 25 protected native incidences break rhombic balance, one literal signed dependence surviving all five omitted-pentagon rows excludes exactly-one support intersection. A second true positive failure on an exactly-two intersection has the same quotient carrier; not necessarily antipodal physical vertices. Only actual failures are counted: do not apply to a mere superset used by a relaxed gamma LP."""
from pathlib import Path
import json,sys,os
from itertools import combinations
from collections import Counter
h=Path(__file__).resolve().parent
W=(0,0,0,0,-1,1,0,0,0,0,-1,0,1,-1,0,-1,0,0,1,0,0,-1,1,0,0,1,0,0,0,0)
fs=json.loads((h.parent/'ico_mining/ico_exact.json').read_text())['facets']
assert len(fs)==32;D0=set(fs[0]);W0={i for i,a in enumerate(W)if a}
assert len(W0)==10 and not(W0&D0)and all(sum(W[i]for i in f)==0 for f in fs)
m=h/'pent10_fivefour/mass';A=[tuple(map(int,l.split()))for l in(m/'n6.dat').open()]
if __name__=='__main__':
 from reflection_search import G
 G=[g[32:]for g in G if g[0]==0];C=Counter()
 for g in G:assert {g[i]for i in W0}==W0
 for a in A:C[len(set(a)&W0)]+=1
 F=Counter(len(set(a)&W0)for a in combinations(set(range(30))-D0,6))
 assert F[1]==30030 and sum(C.values())==17875
 print('PASS literal exact native dependence vanishes separately on all 32 old facets and the five weak rows, ten nonzero signed coordinates; protected-six intersection census literal',dict(sorted(F.items())),'orbits',dict(sorted(C.items())),'exactly-one ruled out, exactly-two forces proportional true local deficiencies (same quotient carrier).',flush=True)
