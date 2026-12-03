from collections import Counter
from itertools import combinations_with_replacement,permutations
from functools import reduce
from operator import xor
for dim in (1,2,3):
 m=(1<<dim)-1
 def span(v):
  z=[0]
  for w in v:z.extend([t^w for t in z]);
  return z
 GL=[span(A) for A in permutations(range(1,m+1),dim)if len(set(span(A)))==m+1]
 for n,k in ((7,3),(6,2)):
  Orbits=set()
  for c in combinations_with_replacement(range(1,m+1),n):
   if len(set(span(c)))<m+1:continue
   ar=[sum(((t&i).bit_count()%2)<<j for j,t in enumerate(c))for i in range(m+1)]
   import math
   if any(math.comb(x.bit_count(),k)%2 for x in ar):continue
   if k==3 and any(sum(math.comb(x.bit_count()-((x>>i)&1),2)for i in range(n)if y>>i&1)%2 for x in ar for y in ar):continue
   Orbits.add(min(tuple(sorted(p[i]for i in c))for p in GL))
  print(n,k,dim,sorted(Orbits))
