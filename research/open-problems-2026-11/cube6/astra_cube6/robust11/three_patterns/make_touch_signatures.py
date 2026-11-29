from pathlib import Path
from itertools import permutations,combinations_with_replacement as cw
import json,sys
p=Path(__file__).resolve().parent;c=sorted(tuple(1-z.count(i)for i in range(7))for z in cw(range(7),5));I={u:i for i,u in enumerate(c)};G=[a+b for a in permutations(range(2))for b in permutations(range(2,7))];V=[s for s in range(1,64)if s!=3]
H=lambda u,s:int(sum(u[i]for i in range(7)if s>>i&1)==1)
gam=[sum(H(u,3|1<<i)-H(u,1<<i)for i in range(2,7))for u in c];Q=[i for i,u in enumerate(c)if H(u,3)];D=[i for i,u in enumerate(c)if not H(u,3)and gam[i]];act=[[I[tuple(u[i]for i in g)]for u in c]for g in G]
with(p/'touch-data.rows').open('w')as f:
 for j,u in enumerate(c):print(j,H(u,3),gam[j],*map(lambda s:H(u,s),V),file=f)
(p/'touch-coefficients.json').write_text(json.dumps(c,separators=(',',':')))
for n in map(int,sys.argv[1:]):
 S=set();R=[]
 for r in cw(Q,n):
  if sum(gam[i]for i in r)<0 or r in S:continue
  O={tuple(sorted(g[i]for i in r))for g in act};S.update(O);R.append(r)
 with(p/f'touch-data.h{n}').open('w')as f:
  for i,r in enumerate(R):print(i,n,*r,file=f)
 print('h',n,'touch multiset S2xS5',len(R),'labelled',len(S),flush=True)
