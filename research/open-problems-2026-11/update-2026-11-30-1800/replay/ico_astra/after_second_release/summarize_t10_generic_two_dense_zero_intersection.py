from pathlib import Path
from collections import Counter
from itertools import product,permutations
import json
P=Path(__file__).resolve().parent
g={**globals()}
s=(P/'t10_concurrent_large_m3_canonical.py').read_text();exec(s[s.index('def bits'):s.index('X0=[]')],g)
q=json.loads((P/'t10_generic_two_dense_zero_intersection_roles.json').read_text())
R=set()
for t,n,a,C in q:
    b=min(g['encode'](C,tuple(((v&3)|((v&4)<<1)|((v&8)>>1)) if x else v for v in a),y)for x in ([False,True]if t==1 else [False])for y in (False,True))
    R.add((t,n,*b))
U=[]
K=Counter();H=Counter()
for t,n,a,C in sorted(R):
    b=[]
    for v in C:
        r=15
        for j in g['bits'](v):r&=a[j]
        b.append(r)
    s=[sum(bool(r>>i&1)for r in b)for i in range(4)]
    assert all(r&3 for r in b if r&12)
    n0=1+sum(bool(x)for x in b)
    H[t,n,n0]+=1
    if n0<=7:continue
    K[t,n,n0,tuple(s)]+=1
    U.append((t,n,a,C,b,s))
print('exact incidence canonical',len(q),'to',len(R),'physical capacity <=7 shapes impossible',dict(sorted(H.items())))
print('remaining useful shapes >=8',len(U),'counts',dict(sorted(K.items())))
(P/'t10_generic_two_dense_zero_intersection_roles_filtered.json').write_text(json.dumps(U,separators=(',',':'))+'\n')
