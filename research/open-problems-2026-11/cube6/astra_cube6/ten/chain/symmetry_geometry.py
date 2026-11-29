"""Generate 1946 normalized noncut columns from their actual integer normals, no stored seed."""
from itertools import permutations
SHAPES=[(60,(-4,1,1,1,1,1,1)),(60,(-3,0,1,1,1,1,1)),(60,(-2,-1,1,1,1,1,1)),(60,(-2,0,0,1,1,1,1)),(60,(-1,-1,0,1,1,1,1)),(60,(-1,0,0,0,1,1,1)),(48,(-3,-1,1,1,1,1,2)),(48,(-2,-2,1,1,1,1,2)),(46,(-3,-2,1,1,1,1,3)),(45,(-2,-1,0,1,1,1,2)),(45,(-1,-1,-1,1,1,1,2))]
def rawrows():
 V=[r for r in range(1,128)if r.bit_count()<=3];rows=[];hits=set()
 for w,s in SHAPES:
  for a in sorted(set(permutations(s))):
   h=sum(1<<j for j,v in enumerate(V)if sum(a[k]for k in range(7)if v>>k&1)==1)
   assert h not in hits and sum((10,2,1)[v.bit_count()-1]for j,v in enumerate(V)if h>>j&1)==w;hits.add(h)
   rows.append([len(rows),w,*a,h])
 assert len(rows)==1946
 return rows

