from pathlib import Path
from collections import Counter
import json
p=Path(__file__).resolve().parent
paths=list((p/'positive_real_spectrum').glob('*.json'))+[p/'positive_spectrum/k27-m66.json'];z=[]
for f in paths:
 d=json.loads(f.read_text());k=int(d['k']);r=int(d['m']);R=d.get('planes')or[(1,c)for c in d['rows']];assert len(R)==r
 h=[sum(sum(c[i]for i in range(6)if s>>i&1)==l for l,c in R)for s in range(64)];assert h==d['hits']and h[0]==0 and min(h[s]for s in range(1,64)if s!=3)>=k and h[3]==d['actual_h'];assert all(sum(c)==2*l and l>0 for l,c in R)
 z.append((k,r,h[3],f.name,dict(sorted(Counter(h[s] for s in range(1,64)if s!=3).items()))))
for row in sorted(z): print(*row)
print('PASS every native plane on every point; G0 if and only if h=0 for that witness')
