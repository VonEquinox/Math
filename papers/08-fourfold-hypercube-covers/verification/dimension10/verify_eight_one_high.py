"""Raw seven-low canonical codes, integer carries of paired lifts, and simplex pointwise carry."""
from itertools import combinations, combinations_with_replacement,permutations,product
from functools import reduce
from operator import xor
def span(V):
 h=[0]
 for v in V:h += [x^v for x in h]
 return h
C=[]
for r in [1,2,3]:
 G=[span(p)for p in permutations(range(1,1<<r),r)if len(set(span(p)))==1<<r];seen=set()
 for s in combinations_with_replacement(range(1,1<<r),7):
  if s in seen or len(set(span(s)))<1<<r:continue
  if any(sum((x&v).bit_count()%2 for x in s)%4>1 for v in range(1<<r)):continue
  for g in G:seen.add(tuple(sorted(g[v] for v in s)))
  C.append(s)
assert C==[(1,1,1,2,2,3,3),(1,1,2,2,3,3,4),(1,2,3,4,5,6,7)]
def e(v,k):
 from math import prod
 return sum(prod(s)for s in combinations(v,k))
for v in range(8):
 b=[(v&x).bit_count()%2 for x in range(1,8)]
 for E in product(range(2),repeat=7):
  x=[t+2*d for t,d in zip(b,E)]
  if e(x,2)%4==0:
   assert e(x,3)%4==(2 if v else 0)
for a,b in product(range(2),repeat=2):
 for E in product(range(2),repeat=6):
  x=[a+2*E[0],a+2*E[1],b+2*E[2],b+2*E[3],a+b+2*E[4],a+b+2*E[5]]
  P=e(x,2)//2%2; phi=e(x,3)//2%2;c=a^b;X=E[0]^E[1]^E[4]^E[5];Y=E[2]^E[3]^E[4]^E[5]
  assert P==(a*a^b*b^a*b^a*X^b*Y) and phi==(a*b*c^a*a*X^b*b*Y)
  if P==0:assert phi==int(bool(a|b))
print('PASS: 3 complete raw classes; simplex and paired integer carry identities')
