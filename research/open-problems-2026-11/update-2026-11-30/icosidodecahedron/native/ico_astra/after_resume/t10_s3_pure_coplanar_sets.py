"""Pure scalar K6 support sets with 2--5 real coplanar native columns.
Combinatorially independent input for exactly three true rank-three
failure directions."""
from real_rays import *
from itertools import combinations
from collections import Counter
import json
E0=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
def pure(J):
 for k in J:
  a,b=E0[k];X={a}
  while True:
   r=len(X)
   for e in J:
    if e==k:continue
    a0,b0=E0[e]
    if a0 in X or b0 in X:X|={a0,b0}
   if len(X)==r:break
  if b not in X:return False
 return True
S,_=data0();V=list(map(list,zip(*S)));p=ref(V)[0];V=[tuple(a[i]for i in p)for a in V]
def norm(v):
 d=next(x for x in v if x!=O);return tuple(div(x,d)for x in v)
F=set();Ps=set();out={}
for J in combinations(range(30),3):
 a=ker([V[j]for j in J]);assert len(a)==1
 Ps.add(norm(a[0]))
for a in Ps:
 m=tuple(i for i,v in enumerate(V)if sumq(mul(x,y)for x,y in zip(a,v))==O)
 if len(m)>=4:F.add(m)
for k in (2,3):
 out[k]=sorted(sum(1<<i for i in J)for J in combinations(range(30),k)if pure(J))
for k in (4,5):
 P0={J for F0 in F if len(F0)>=k for J in combinations(F0,k)}
 out[k]=sorted(sum(1<<i for i in J)for J in P0 if pure(J))
print('literal physical coplanar pure-flow 2..5 catalogue',dict(Counter(map(len,F))),{k:len(m)for k,m in out.items()},flush=True)
(P/'t10_s3_pure_coplanar_sets.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
