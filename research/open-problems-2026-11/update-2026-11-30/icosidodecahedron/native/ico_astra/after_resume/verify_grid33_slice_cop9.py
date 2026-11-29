from real_rays import *
from itertools import combinations,combinations_with_replacement
from collections import Counter
import json
R=list(combinations_with_replacement(range(6),3));T={tuple(tuple((x>y)-(x<y)for y in b)for x in a)for a in R for b in R}
assert len(T)==120
C=Counter()
for Hh in T:
 z=sum(r.count(0)for r in Hh)
 if z==9:continue
 v=z+sum(r.count(-1)*r.count(1)for r in (*Hh,*zip(*Hh)));C[v]+=1
assert max(C)==8
print('PASS independent 3x3 proper additive height slices',dict(sorted(C.items())),flush=True)
S=list(zip(*data0()[0]));p=ref(S)[0];V=[tuple(s[i]for i in p)for s in S]
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
def pure(R):
 for j in R:
  a,b=K[j];S={a};prev=set()
  while S!=prev:
   prev=set(S)
   for i in R:
    if i!=j and set(K[i])&S:S.update(K[i])
  if b not in S:return False
 return True
H0=set()
for K0 in combinations(V,3):
 q=ker(list(K0));assert len(q)==1;q=q[0];d=next(v for v in q if v!=O)
 H0.add(tuple(div(v,d)for v in q))
P0=set()
for n in H0:
 I=tuple(i for i,c in enumerate(V)if sumq(mul(a,b)for a,b in zip(n,c))==O)
 if len(I)>=9:P0.add(I)
assert len(P0)==6 and all(len(t)==10 for t in P0)
N=set()
for g in P0:
 for F in combinations(g,9):
  assert not pure(F)
  N.add(F)
assert len(N)==60
print('PASS pure native 9 columns always span W4: all 6 equatorial ten-point planes, all 60 deletions have a true K6 bridge')
