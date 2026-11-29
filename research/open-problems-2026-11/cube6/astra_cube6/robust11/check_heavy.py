"""Recompute the only eligible maximal nonunit sheets from every catalogue entry, not from a stored majority-weight line."""
from itertools import permutations
from pathlib import Path
import collections
P=Path(__file__).resolve().parent;cs=set();V=[s for s in range(1,128)if s.bit_count()<=3]
for line in (P.parents[1]/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
 d,*a,m=map(int,line.split());cs.add((d,tuple(sorted(a+[2*d-sum(a)]))))
assert len(cs)==243
D=collections.defaultdict(list)
for d,a in cs:
 w=sum((10,2,1)[v.bit_count()-1]for v in V if sum(a[i]for i in range(7)if v>>i&1)==d)
 D[w].append((d,a))
assert set(w for w in D if w>=47)=={48,60}
assert set(D[48])=={(1,(-3,-1,1,1,1,1,2)),(1,(-2,-2,1,1,1,1,2))}
assert sum(len(set(permutations(a)))for d,a in D[48])==315
assert sum(len(set(permutations(a)))for d,a in D[60])==462
print('PASS 243 maximal projective coefficient orbits: heavy only 315 sheets of weight 48/60, 462 unit sheets; next nonunit at most 46/60.')
