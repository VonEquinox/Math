"""Denominator four, three independent pairs. Necessary raw-column census."""
from itertools import combinations_with_replacement,product
from collections import Counter
def dot(i,j):return (i&j).bit_count()%2
def T(s,v,w,z):
 def J(i,z):return ((z>>i)&1)^dot(s,z)^(((s>>i)&1)&(dot(7,z)^dot(s,z)))
 return (sum(((a&b)>>i&1)*J(i,c) for a,b,c in [(v,w,z),(w,z,v),(z,v,w)] for i in range(3))+dot(s,v)*dot(s,w)*dot(s,z))%2
for s in (0,1,3,7):
 forbidden=[tuple(Counter(t).items()) for t in combinations_with_replacement(range(1,8),3) if T(s,*t)]
 valid=[]
 for m in product(range(6),repeat=7):
  wt=[sum(x for v,x in enumerate(m,1) if v>>i&1) for i in range(3)]
  if any(t<4 or t%2 for t in wt): continue
  if any(all(not dot(u,v) for v,x in enumerate(m,1) if x) for u in range(1,8)):continue
  if any(all(m[v-1]>=k for v,k in t) for t in forbidden):continue
  valid.append(m)
 print(s,valid,flush=True)
 assert valid==([(0,0,1,0,1,1,2)] if s==7 else [])
