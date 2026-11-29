from itertools import product
from collections import Counter
from math import factorial,prod
import sys
e=int(sys.argv[1])if len(sys.argv)>1 else 5
keys=[(i,j,k)for i,j,k in product(range(0,5,2),[0,2],range(7))if i+j+k]
def go(right,h,last,L):
 if h==0:
  if any(right):return
  a=b=c=0; blocks=[]
  for i,j,k in L:
   blocks.append(((1<<i)-1)<<a | ((1<<j)-1)<<(4+b) | ((1<<k)-1)<<(6+c));a+=i;b+=j;c+=k
  sizes=Counter(L); sym=prod(factorial(t)for t in sizes.values())*prod(factorial(i)*factorial(j)*factorial(k)for i,j,k in L)
  label=factorial(4)*factorial(2)*factorial(6)//sym
  yield label,blocks
  return
 for d in range(last,len(keys)):
  t=keys[d];r=tuple(a-b for a,b in zip(right,t))
  if min(r)>=0 and sum(r)>=h-1:yield from go(r,h-1,d,L+[t])
for i,(n,b) in enumerate(go((4,2,6),12-e,0,[])):print(i,n,*b)
