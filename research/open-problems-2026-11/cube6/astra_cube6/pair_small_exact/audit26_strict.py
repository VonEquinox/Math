from pathlib import Path
import json,sys
from itertools import product
from collections import Counter
p=Path(__file__).resolve().parent;X=p/'k26m63';Z=json.loads((X/'jobs.json').read_text());sig=set();k=26;r=63;W=[(6,0,0),(5,5,0),(5,0,10),(4,8,4),(4,4,12),(3,9,12),(2,10,20)]
for S in (0,1):
 for c,e,d in product(range(r+1),repeat=3):
  f=7*k+S-2*r-3*c-2*e-2*d;g=r-c-e-d-f
  if min(f,g)<0:continue
  row=(0,0,c,d,e,f,g);t=tuple(sum(z*w[i]for z,w in zip(row,W))for i in range(3));P=t[1]-20*k;T=t[2]-35*k
  if min(P,T)<0:continue
  assert 10*S+2*P+T==10
  for si in (['none'] if not S else ['0','2']):sig.add((f'cfg-h0-{si}.dat',0,0,c,e,P,T,0))
J={tuple(z[:8]):i for i,z in enumerate(Z)if z[7]==0};assert sig==set(J)and len(J)==16;D=[0]*7
for i in sorted(J.values()):
 a=(X/f'{i}.log').read_text().splitlines();hh=list(map(int,a[0].split()));assert hh[0]==i and a[1].startswith('COMPLETE 0 range 0 %d labels %d'%(hh[-1],hh[-2])) and a[1].endswith('native systems zero');w=a[1].split();D=[u+v for u,v in zip(D,[1,hh[-1],hh[-2]]+[int(w[w.index(z)+1])for z in('marks','upper','terminal','nodes')])]
assert D==[16,38,3115,28,134247,0,0];print('PASS original plane-degree outer census + complete exact zero-hole logs',D)
w=p.parent/'robust11/three_patterns';f=json.loads((w/'positive_real_spectrum/strict-k26-m64.json').read_text());q=f['planes'];h=[sum(sum(c[i]for i in range(6)if s>>i&1)==d for d,c in q)for s in range(64)];assert len(q)==64 and h==f['hits'] and h[0]==h[3]==0 and min(h[s]for s in range(1,64)if s!=3)==26;print('PASS physical 64-sheet upper',dict(sorted(Counter(h[s]for s in range(1,64)if s!=3).items())),'strict G0(26)=64')
