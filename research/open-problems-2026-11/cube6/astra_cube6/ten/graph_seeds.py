from itertools import permutations,combinations
from collections import Counter
from pathlib import Path
p=Path(__file__).resolve().parent.parent.parent;r=p/'.research-runs-q10';E=list(combinations(range(7),2));cm={int(a[1]):int(a[0]) for l in open(r/'six10.graphs')if (a:=l.split())};se=Counter(int(l.split()[2])for l in open(r/'freegood1'))
for m,n in se.items():
 hit=set()
 for q in permutations(range(7)):
  x=sum(1<<E.index(tuple(sorted([q[u],q[v]]))) for i,(u,v) in enumerate(E)if m>>i&1)
  if x in cm:hit.add(cm[x])
 assert len(hit)==1
 print(m,n,hit.pop())
