from pathlib import Path
from itertools import product,combinations
from collections import Counter
import json
p=Path(__file__).resolve().parent;lines=(p/'local-one3.log').read_text().splitlines();i=next(i for i,l in enumerate(lines)if l.startswith('VERIFIED CONCENTRATED3'));rows=[list(map(int,l.split()))for l in lines[i+1:i+28]];assert len(rows)==27 and all(len(r)==8 for r in rows);H=Counter();weak={};ws=Counter();V=[s for s in range(1,128)if s.bit_count()<=3]
for d,*a in rows:
 assert d>0 and sum(a)==2*d;w=sum((10,2,1)[s.bit_count()-1] for s in V if sum(c for j,c in enumerate(a)if s>>j&1)==d);ws[w]+=1
for x in product((0,1),repeat=6):
 h=sum(sum(c*t for c,t in zip(a,x))==d for d,*a in rows)
 if not any(x):assert h==0;continue
 H[h]+=1
 if h<11:weak[tuple(j+1 for j,z in enumerate(x)if z)]=h
assert H=={8:1,11:38,12:22,13:2}and weak=={(4,):8};obj={'six_dimensional_native_rows':[{'rhs':d,'coefficients':a[:6]}for d,*a in rows],'augmented_certificate_rows':rows,'native_weak_coordinate_set':[4],'histogram':dict(sorted(H.items())),'weight_sixtieths':dict(sorted(ws.items()))};(p/'concentrated3-witness.json').write_text(json.dumps(obj,indent=1)+'\n');print('PASS all native 64 inputs, exactly the fourth coordinate unit vector has 8 hits, all other nonzero points have at least 11. Histogram',dict(sorted(H.items())),'harmonic weights',dict(sorted(ws.items())))
