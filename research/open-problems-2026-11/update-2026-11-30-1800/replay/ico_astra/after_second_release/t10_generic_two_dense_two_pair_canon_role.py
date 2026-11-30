from pathlib import Path
from collections import Counter
from itertools import product,permutations
import json
P=Path(__file__).resolve().parent
s=(P/'t10_concurrent_large_m3_canonical.py').read_text()
g={**globals()}
q=s.index('Q=json.loads')
exec(s[s.index('def bits'):s.index('X0=[]')],g)
earlier=g['encode']
R=[]
for n,a,L,h,sh in json.loads((P/'t10_generic_2dense_2pair_after_saturation.json').read_text()):
    assert sh[2:]==[2,2]
    x=min(earlier(L,tuple(((v&3)|((v&4)<<1)|((v&8)>>1))if s else v for v in a),p)for p in (False,True)for s in (False,True))
    R.append((n,*x))
U=[]
for n,a,C in sorted(set(R)):
    b=[]
    for q in C:
        z=15
        for j in g['bits'](q):z&=a[j]
        b.append(z)
    sh=[sum(bool(z>>i&1)for z in b)for i in range(4)]
    assert sh[2:]==[2,2] and all(z&12!=12 for z in b)
    U.append((n,a,C,b,sh))
print('actual role incidence isomorphism after fixed rays:',len(R),'->',len(U),dict(sorted(Counter(n for n,*_ in U).items())))
(P/'t10_generic_two_dense_two_pair_roles.json').write_text(json.dumps(U,separators=(',',':'))+'\n')
