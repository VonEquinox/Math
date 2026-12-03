from itertools import combinations_with_replacement,permutations
from functools import reduce
from operator import xor
from collections import Counter
def rank(a):
 b={}
 for v in a:
  while v:
   j=v.bit_length()
   if j not in b:b[j]=v;break
   v^=b[j]
 return len(b)
def vals(a,r):return sum(((((sum((v&i).bit_count()%2 for i in a))//2)%2)<<v)for v in range(1<<r))
def lin(r,i):return sum(((v&i).bit_count()%2)<<v for v in range(1<<r))
def canon(a,r):return min(tuple(sorted(reduce(xor,(v for k,v in enumerate(b)if i>>k&1),0)for i in a))for b in permutations(range(1,1<<r),r)if rank(b)==r)
for n in (5,6):
 for r in range(1,4):
  c={};L=[lin(r,i)for i in range(1<<r)];prod={i&j for i in L for j in L}
  for a in combinations_with_replacement(range(1,1<<r),n):
   if reduce(xor,a)or rank(a)!=r:continue
   v=vals(a,r)
   if v in prod:c[canon(a,r)]=v.bit_count()
  if c:print(n,r,sorted(c))
