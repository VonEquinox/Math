"""With one bad denominator the good [l,l-4,>=3] code must be spanned by triples."""
from itertools import combinations
from collections import Counter
from math import comb
for l in range(10,16):
 hist=Counter()
 for miss in combinations(range(1,16),15-l):
  A=[a for a in range(1,16) if a not in miss]; pos={a:i for i,a in enumerate(A)}; basis={}
  for i,j in combinations(range(l),2):
   k=pos.get(A[i]^A[j],-1)
   if k<=j:continue
   x=(1<<i)|(1<<j)|(1<<k)
   while x:
    b=x.bit_length()-1
    if b in basis:x^=basis[b]
    else:basis[b]=x;break
  hist[len(basis)]+=1
 assert hist=={l-4:comb(15,l)}
 print(l,l-4,comb(15,l),'PASS')
