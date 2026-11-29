"""Complete S_3 x S_7 block shapes for |P|=|Q|=4, |P∩Q|=3."""
from itertools import product
from collections import Counter
from math import factorial,prod
import sys
e=int(sys.argv[1]);D=(3,1,1,7);starts=(0,3,4,5)
keys=[t for t in product(*(range(x+1)for x in D))if sum(t)and (t[0]+t[1])%2==0 and (t[0]+t[2])%2==0]
def go(v,h,last,L):
 if not h:
  if any(v):return
  st=list(starts);out=[]
  for a in L:
   z=0
   for j,x in enumerate(a):z|=((1<<x)-1)<<st[j];st[j]+=x
   out.append(z)
  sz=Counter(L);N=prod(factorial(x)for x in D)//(prod(factorial(s)for s in sz.values())*prod(factorial(x)for r in L for x in r))
  yield N,out;return
 for j in range(last,len(keys)):
  s=keys[j];r=tuple(a-b for a,b in zip(v,s))
  if min(r)>=0 and sum(r)>=h-1:yield from go(r,h-1,j,L+[s])
for j,(n,b)in enumerate(go(D,12-e,0,[])):print(j,n,*b)
