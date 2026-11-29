"""Any true rank-two failure kernel plane with 5 raw slots can contribute
only a 3-dimensional balanced span, and the true calibrated b is outside
W. Thus no such group may receive four independent native columns."""
from real_rays import *
from collections import Counter
import json
S,_=data0()
X=json.loads((P/'t10_rank3_w26_m9_l0_stars_survivors.json').read_text())
W=[list(x)for x in zip(*S)];p=ref(W)[0]
W=[[a[i]for i in p]for a in W]
@lru_cache(None)
def rank(j):return len(ref([W[i]for i in j])[0])
O=[];T=Counter()
for z in X:
 _,u,b,ex,R,DD,g=z
 r=tuple(sorted(rank(tuple(j))for j in g if len(j)>=4))
 T[r]+=1
 if max(r)<=3:O.append(z)
print('literal independent native columns within one actual failure plane',dict(T),'stay',len(O),flush=True)
(P/'t10_rank3_w26_m9_l0_coplanar_survivors.json').write_text(json.dumps(O,separators=(',',':'))+'\n')
