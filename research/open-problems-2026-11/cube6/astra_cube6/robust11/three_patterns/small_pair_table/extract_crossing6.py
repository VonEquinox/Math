from pathlib import Path
from itertools import combinations
from collections import Counter
from fractions import Fraction as F
from math import lcm
import json
d=Path(__file__).resolve().parent;dest=d.parent/'positive_real_spectrum/free-k6-m15.json';idx,mark=map(int,(d/'crossing6.err').read_text().split()[1:]);masks=list(map(int,(d/'crossing6.out').read_text().split()));assert len(masks)==14
def lift(ma):
 base=[]
 for s in range(1,64):
  if not ma>>(s-1)&1:continue
  a=[F((s>>j)&1)for j in range(6)]+[F(1)]
  for j,b in base:
   v=a[j];a=[u-v*z for u,z in zip(a,b)]
  j=next((j for j,v in enumerate(a[:6])if v),None)
  if j is None:assert a[6]==0;continue
  x=a[j];a=[v/x for v in a];base=[(i,[v-c[j]*u for v,u in zip(c,a)])for i,c in base];base.append((j,a));base.sort()
 assert len(base)==6;rr=[r[-1]for j,r in base];dd=lcm(*(u.denominator for u in rr));c=[int(u*dd)for u in rr];m=sum(1<<(s-1)for s in range(1,64)if sum(c[i]for i in range(6)if s>>i&1)==dd);assert m==ma;c.append(2*dd-sum(c));return dd,c
rows=[lift(m)for m in masks]+[(1,[0,0,0,0,0,1,1])];g=[i for i in range(7)if mark>>i&1]+[i for i in range(7)if not mark>>i&1];Y=[(dd,[c[i]for i in g])for dd,c in rows]
def hit(c,dd,x):return sum(c[i]for i in range(7)if x>>i&1)==dd
y=[sum(hit(c,dd,s)for dd,c in Y)for s in range(64)];V=[s for s in range(1,64)if s!=3];assert y[0]==0 and min(y[s]for s in V)==6 and len(Y)==15 and 0<y[3]<6
for pole in range(7):
 for s in range(128):
  if s>>pole&1:continue
  assert sum(sum(c[i]*(1-2*int(bool(s>>i&1)))for i in range(7))==0 for dd,c in Y)==y[min(s,127^s)]
z=dict(k=6,m=15,actual_h=y[3],group=f'five-dimensional optimal six-cover lift, pointed template {idx}, extra short position {mark}',planes=Y,hits=y);dest.write_text(json.dumps(z,separators=(',',':')))
print('PASS G(6)=15: complete physical 15-plane positive; q',y[3],'other counts',dict(sorted(Counter(y[s]for s in V).items())),'15 physical primitive rows',len(Y),'number nonunits',sum(dd!=1 or max(c)>1 for dd,c in Y))
