from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from math import lcm
import json,sys,numpy as np
p=Path(__file__).resolve().parent;o=Path(sys.argv[1]);s=(p/'primal.out').read_text().split();assert s[:2]==['NATIVE','graph'];i=int(s[2]);ids=list(map(int,s[6:]));g=json.loads((o/f'{i}.json').read_text());col=np.fromfile(o/'noncut.u64',np.uint64);masks=g['cuts']+[int(col[j])for j in ids];assert len(masks)==13
exec((p.parent/'extract_crossing6.py').read_text().split('def lift(ma):')[1].split('rows=[lift(')[0].join([]))if False else None
src=(p.parent/'extract_crossing6.py').read_text();exec('def lift(ma):'+src.split('def lift(ma):')[1].split('rows=[lift(')[0]);R=[lift(m>>1)for m in masks];h=[sum(sum(c[j]for j in range(6)if v>>j&1)==d for d,c in R)for v in range(64)];V=[v for v in range(1,64)if v!=3];assert h[0]==0 and min(h[v]for v in V)==5 and all(x==sum(1<<v for v in range(1,64)if sum(c[j]for j in range(6)if v>>j&1)==d)for x,(d,c)in zip(masks,R))
for pole in range(7):
 for v in range(128):
  if v>>pole&1:continue
  assert sum(sum(t*(1-2*((v>>j)&1))for j,t in enumerate(c))==0 for d,c in R)==h[min(v,127^v)]
out=p.parents[1]/'positive_real_spectrum';prefix='strict'if not h[3] else'free';(out/f'{prefix}-k5-m13.json').write_text(json.dumps(dict(k=5,m=13,actual_h=h[3],group=f'punctured cut graph {i}; {len(g["cuts"])} cuts',planes=R,hits=h),separators=(',',':')))
print('PASS literal exact G(5)=13 with',len(g['cuts']),'cuts and',len(ids),'other normals; q',h[3],'normal points',dict(sorted(Counter(h[v]for v in V).items())))
