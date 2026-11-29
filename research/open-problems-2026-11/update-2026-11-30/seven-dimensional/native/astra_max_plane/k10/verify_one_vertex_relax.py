"""Independent direct checker: 7 digits are the deficits in the augmented integer normal c'_i=1-digit_i."""
import json,sys
from fractions import Fraction as F
from math import comb,ceil
from collections import Counter
from pathlib import Path
z=json.loads((Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('one_vertex_relax.json')).read_text())
for k,o in z.items():
    planes=o['planes'];v=o['target6'];assert (min(v.bit_count(),7-v.bit_count())==int(k) and 0<v<64)
    assert sum(planes.values())==25 and all(len(c)==7 and sum(map(int,c))==5 and cnt>0 for c,cnt in planes.items())
    cov={s:sum(n for c,n in planes.items() if sum(1-int(c[j]) for j in range(6) if s>>j&1)==1) for s in range(1,64)}
    assert all(x>=10-(s==v) for s,x in cov.items())
    bound=10*sum(F(1,j) for j in range(1,7))-F(1,v.bit_count()*comb(6,v.bit_count()));assert ceil(bound)==25
    print('six-dimensional original target',v,'multiplicity',cov[v],'profile',dict(sorted(Counter(cov.values()).items())),'exact optimum',ceil(bound),'rational lower',bound)
