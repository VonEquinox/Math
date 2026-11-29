from itertools import combinations_with_replacement,product
from math import factorial
from collections import Counter
for n in range(2,9):
 hits={}
 for l in [n-2,n-1]:
  a=[0]*(1<<n);v=0
  for x in combinations_with_replacement(range(n),l):
   D=Counter(x);m=factorial(l)
   for u in D.values():m//=factorial(u)
   v+=m
   for s in range(1,1<<n):
    if sum(1-D[j]for j in range(n)if s>>j&1)==1:a[s]+=m
  assert v==n**l
  if n<=4:
   c=[0]*(1<<n)
   for w in product(range(n),repeat=l):
    for s in range(1,1<<n):
     c[s]+=s.bit_count()-sum(1 for letter in w if s>>letter&1)==1
   assert c==a
  hits[l]=a
 left,right=hits[n-2],hits[n-1]
 assert [r-(n-1)*s for s,r in zip(left,right)]==[0]*((1<<n)-1)+[n**(n-1)]
 print('PASS',n,'native points',1<<n,'trade old/new',(n-1)*n**(n-2),n**(n-1),'mark change',right[-1],flush=True)
