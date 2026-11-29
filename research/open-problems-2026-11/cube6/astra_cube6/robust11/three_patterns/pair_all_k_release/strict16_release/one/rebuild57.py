"""Orbit-stabilizer only for a single marked mandatory nonunit sheet; never assumes that an entire prospective cover is symmetric."""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
from math import factorial
import sys
p=Path(__file__).resolve().parent;sh=set()
for row in Path(sys.argv[1]).read_text().splitlines():
 d,*c,m=map(int,row.split());assert len(c)==6;c.append(2*d-sum(c));sh.add((d,tuple(sorted(c))))
assert len(sh)==243
G=list(a+b for a in permutations(range(2)) for b in permutations(range(2,7)))
V=[s for s in range(128)if s.bit_count()in(1,2,3)]
rows=[];total=0
for d,c in sorted(sh):
 loss=60-sum((0,10,2,1)[s.bit_count()] for s in V if sum(c[j]for j in range(7)if s>>j&1)==d)
 assert loss==0 or loss>=12
 if not 0<loss<=20:continue
 for aa in sorted(set(combinations(c,2))):
  left=list(c)
  for x in aa:left.remove(x)
  cc=aa+tuple(left);rows.append((loss,d,*cc));orb={tuple(cc[j]for j in g)for g in G};assert len(orb)*sum(tuple(cc[j]for j in g)==cc for g in G)==240;total+=len(orb)
assert len(rows)==57 and total==2660
(p/'all57.dat').write_text(''.join(' '.join(map(str,r))+'\n'for r in rows));print('PASS real primitive loss<=20: 57 ordered-pair-stabilized orbits, 2660 physically distinct nonunit sheets.',flush=True)
