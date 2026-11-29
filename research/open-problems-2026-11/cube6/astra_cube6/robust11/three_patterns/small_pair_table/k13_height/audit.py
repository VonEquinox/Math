"""Audit without using the eliminated shape equations. Enumerate seven nonnegative counts directly; independently compare to all stored source cases, not status counters."""
from pathlib import Path
from itertools import product
from collections import Counter
import json,sys
p=Path(__file__).resolve().parent;o=Path(sys.argv[1]);J=json.loads((p/'k13m32/jobs.json').read_text());assert len(J)==94
shape=[(6,0,0),(5,5,0),(5,0,10),(4,8,4),(4,4,12),(3,9,12),(2,10,20)];ks=set()
for a in range(8):
 for w in range(10):
  for c in range(10):
   for e in range(15):
    if a+w+c+e>32:continue
    for d in range(1+32-a-w-c-e):
     # Singleton excess 0 or 1 pins other 2111 count; then count of cuts pinned by the total.
     for S in(0,1):
      u=27+S-4*a-3*w-3*c-2*e-2*d;v=32-a-w-c-e-d-u
      if min(u,v)<0:continue
      counts=(a,w,c,d,e,u,v)
      abc=tuple(sum(m*col[j]for m,col in zip(counts,shape))for j in range(3));Z,P,T=abc[0]-7*13,abc[1]-20*13-12,abc[2]-35*13
      if min(P,T)<0 or Z!=S or 10*S+2*P+T!=11:continue
      for n,out in ([('none',0)]if not S else[('0',0),('2',1)]):
       if 4*a+3*w<=36+out:ks.add((f'cfg-h12-{n}.dat',a,w,c,e,P,T,12,240 if n=='none'else 120 if n=='0'else 48))
assert set(map(tuple,J))==ks
tot=Counter()
for i,z in enumerate(J):
 n,h,s=json.loads((o/f'{i}.done').read_text());assert i==n and len(h)==7 and h[0]==12 and h[3:5]==z[5:7];assert s.startswith(f'COMPLETE 12 range 0 {h[-1]} labels {h[-2]}')and s.endswith('native systems zero');v=s.split();tot.update(outer=1,orbits=h[-1],labels=h[-2]);tot.update({k:int(v[v.index(k)+1])for k in ('marks','upper','terminal','nodes')})
print('PASS all uneliminated seven type profiles (S marked while preserving q); all 94 actual zero logs:',dict(tot))
