"""Exact rational LP separation, checked by elementary integer orbit enumeration; no optimizer."""
from itertools import combinations
from collections import Counter
from math import comb
V=((-1,1,1,1),(-2,1,1,1,1),(-1,-1,1,1,1,1),(-3,1,1,1,1,1),(-2,-1,1,1,1,1,1),(-1,-1,-1,1,1,1,1,1))
G={}
for v in V:
 a=tuple(sorted(v+(0,)*(11-len(v))));z=a.count(1)-3
 for j,k in combinations(range(11),2):
  b=tuple(sorted([a[r]for r in range(11)if r not in (j,k)]+[a[j]+a[k]]))
  G[b]=min(z,G.get(b,99))
def sub(v):
 h=Counter({(0,0):1})
 for j in v:
  q=h.copy()
  for (k,t),w in h.items():q[k+1,t+j]+=w
  h=q
 return h
data={6:({(1,0):140,(1,1):130,(1,2):30,(3,0):64,(3,1):13,(3,2):4},240,1680,3120,6,1600),8:({(1,0):38,(1,1):17,(3,0):4,(3,1):1,(3,2):2},0,108,384,9,808),10:({(1,0):50,(5,0):1},0,40,240,15,1008)}
for s,(w,local,ex,cap,lmax,gap) in data.items():
 demand=4*sum(z*comb(s,i)*comb(10-s,j)for (i,j),z in w.items())
 assert demand-8*cap-2*ex-lmax*local==gap>0
 n=0
 for base,z in G.items():
  for C in set(tuple(base[j]for j in c)for c in combinations(range(10),s)):
   ca=Counter(base);ca.subtract(C);O=list(ca.elements());ic,oc=sub(C),sub(O);sc=0
   for (i,j),x in w.items():sc+=x*sum(v*oc[j,1-t]for (r,t),v in ic.items()if r==i)
   assert sc<=cap+ex*z+local*all(v==0 for v in O),(s,C,O,sc);n+=1
 print(s,n,'orbits checked; exact deficit',gap)
