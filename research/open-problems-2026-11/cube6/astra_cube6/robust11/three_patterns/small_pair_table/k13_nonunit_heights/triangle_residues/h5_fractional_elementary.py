"""No optimizer, no symbolic library, independent exact original point products."""
from itertools import combinations
from fractions import Fraction as Q
from math import comb,lcm
from pathlib import Path
import json
p=Path(__file__).resolve().parent;V=frozenset(range(7));extra={(0,1):Q(3,2),(0,4):Q(1),(1,4):Q(1),(3,4):Q(1)};w={k:Q(1,k*comb(6,k))for k in range(1,7)};rec={}
for k in sorted(V):
 I=sorted(V-{k});S=[frozenset(u)for l in range(1,7)for u in combinations(I,l)];E={frozenset(u)if k not in u else V-set(u):x for u,x in extra.items()}
 wt={s:13*w[len(s)]+sum(q*((-1)**(len(s&t)+1))*w[len(s|t)] for t,q in E.items())for s in S};m=min(wt.values());period=lcm(*(x.denominator for x in wt.values()))
 for u in S:assert sum(v for s,v in wt.items()if len(s&u)==1)==13+E.get(u,0)
 print('PASS chart',k,'minimum sharp weight',m,'negative',sum(v<0 for v in wt.values()),'rational denominator',period,'sum',sum(wt.values()),flush=True)
 if m<=0:continue
 assert (m,period,sum(wt.values()))==(Q(1,60),120,32);H=[]
 for s,v in wt.items():
  r=[2-len(s)if i==k else int(i in s)for i in range(7)];H.append((r,int(120*v)))
 assert sum(n for r,n in H)==3840
 for v in range(128):
  u=frozenset(i for i in V if v>>i&1);a=u if len(u)<=3 else V-u;t=0 if not a else 1560+120*extra.get(tuple(sorted(a)),0)
  assert sum(n for r,n in H if sum(r[i]for i in u)==1)==t
 rec[k]=H
assert rec.keys()=={2,5,6}
(p/'h5-endpoint-elementary-scale120.json').write_text(json.dumps({'scale':120,'chart':2,'rows':rec[2]},separators=(',',':')));print('PASS primitive positive binary-chart scale120; pointwise q=1740, ordinary13*120=1560, 3 pairs=1680, total sheets3840')
