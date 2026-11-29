"""Exact trace-to-normal library, five-dimensional 10-cover, marked one surviving good of odd weight four."""
from itertools import permutations,combinations
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys
GOOD={(0,0,-1,1,1,1):0,(-2,0,1,1,1,1):1,(-1,-1,0,1,1,2):1,(-1,-1,0,0,1,3):1}
GOOD={tuple(sorted(k)):v for k,v in GOOD.items()}
@lru_cache(None)
def direction(m):
 A=[[F(x>>i&1)for i in range(5)]+[F(1)]for x in range(1,32)if m>>(x-1)&1];k=0
 for i in range(5):
  t=next((t for t in range(k,len(A))if A[t][i]),None)
  if t is None:continue
  A[k],A[t]=A[t],A[k];A[k]=[v/A[k][i]for v in A[k]]
  for j,r in enumerate(A):
   if j!=k and r[i]:A[j]=[v-r[i]*u for v,u in zip(r,A[k])]
  k+=1
 assert all(not any(r)for r in A[k:])
 if k!=5:
  assert k==4 and m==139
  return 1,1,1,1,99,99
 x=[r[-1]for r in A[:5]];x.append(2-sum(x))
 if any(v.denominator!=1 for v in x):
  assert x==[F(1,3)]*6
  return None
 return tuple(map(int,x))
def raw(q):return sum((j&1)<<i for i,j in enumerate(q))
V=set();T=set();nsource=0;good=Counter()
for idx,l in enumerate(open(sys.argv[1])):
 no,sz,*m=map(int,l.split());D=tuple(direction(x)for x in m)
 if not all(x is not None for x in D):continue
 for j,g in enumerate(D):
  ty=GOOD.get(tuple(sorted(g)))
  if ty is None:continue
  assert raw(g).bit_count()==4;good[(idx,ty)]+=1
  for p in permutations(range(6)):
   d=[tuple(x[i]for i in p)for x in D]
   gs=raw(d[j]);other=tuple(sorted(x for i,x in enumerate(d)if i!=j))
   T.add((gs,ty,other))
   V.update(x for x in other if 99 not in x)
V=sorted(V);ix={x:i for i,x in enumerate(V)}
O=Path(sys.argv[2]);O.mkdir(parents=True,exist_ok=True)
with (O/'vec.txt').open('w')as f:
 for v in V:print(*v,file=f)
with (O/'profiles.txt').open('w')as f:
 for g,ty,D in sorted(T):
  nfr=sum(99 in x for x in D)
  for parts in range(1<<nfr):
   out=[];q=[]
   po=0
   for x in D:
    out.append(ix.get(x,len(V)))
    if 99 not in x:q.append(raw(x))
    else:
     c=(parts>>po)&1;po+=1;q.append(sum((c if v==99 else v&1)<<i for i,v in enumerate(x)))
   print(g,ty,*out,*q,file=f)
print("Library candidate projected integer directions",len(V),"labelled marked profiles",len(T),"marked classes",(len({i for i,t in good})),dict(good))
