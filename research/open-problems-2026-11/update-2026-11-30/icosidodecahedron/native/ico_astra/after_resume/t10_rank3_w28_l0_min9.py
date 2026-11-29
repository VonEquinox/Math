from pathlib import Path
from itertools import combinations
from collections import Counter
import json
P=Path(__file__).resolve().parent
a=json.loads((P/'rank5_all_real_graphs.json').read_text())
F=Counter()
for E,meta in a:
 if meta[0][-1]!=28:continue
 Q=Counter(v for e in E for v in e);V=[v for v in Q if Q[v]>=2];assert len(V)==14
 ix={v:i for i,v in enumerate(V)};W=[(1<<ix[a])|(1<<ix[b])for a,b in E if a in ix and b in ix]
 X=Counter()
 for C in range(1,1<<len(V)):
  r=C.bit_count()
  if r>10:continue
  W0=[e for e in W if e&C==e]
  if len(W0)<r+1:continue
  X[r,len(W0)]+=1
  for D in combinations(W0,r+1):
   for b in range(14):
    if not C>>b&1:continue
    col=C^(1<<b);n=0;gg=[]
    while col:
     e=col&-col;g=e
     while True:
      t=g
      for a in D:
       c=a&~(1<<b)
       if c&g:t|=c
      if t==g:break
      g=t
     col&=~g;gg.append(g.bit_count())
    if max(gg)<=5:n+=1;X['accepted',r]+=1
 for k,v in X.items():F[k]+=v
print('M9 no positive pairs true w28 components',dict(F),flush=True)
