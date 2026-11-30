"""Canonical out of true generic one-big residual charts and short/circuit masks."""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
from math import gcd
import json
P=Path(__file__).resolve().parent
def mask(E):return sum(1<<i for i in E)
def cross(a,b):
 x,y,z=a;u,v,w=b
 return y*w-z*v,z*u-x*w,x*v-y*u
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def det(a,b,c):return dot(cross(a,b),c)
def same(a):return all(z<0 for z in a)or all(z>0 for z in a)
def circ(X):
 X=[z[:3]for z in X]
 for n in (2,3,4):
  for I in combinations(range(10),n):
   Z=[X[i]for i in I]
   if n==2:
    a,b=Z;k=not any(cross(a,b))and dot(a,b)<0
   elif n==3:
    a,b,c=Z;k=False
    if det(a,b,c)==0:
     for j in range(3):
      e=tuple(i==j for i in range(3))
      if det(a,b,e):
       k=same((det(b,c,e),-det(a,c,e),det(a,b,e)));break
   else:
    a,b,c,d=Z;k=same((det(b,c,d),-det(a,c,d),det(a,b,d),-det(a,b,c)))
   if k:yield mask(I)

def canonical(X):
 def form(a):
  d=gcd(*a)
  return tuple(x//d for x in a)
 return min(tuple(sorted(form(tuple(g*x[j]for j in (0,*p)))for x in X))
                  for p in permutations((1,2,3)) for g in (-1,1))
all0={}
for l in (P/'generic_one_big_candidates.dat').read_text().splitlines():
 r,n,*w=map(int,l.split()[1:]);v=w[4:];assert len(v)==30
 X=canonical([(*z,-sum(z))for z in zip(v[::3],v[1::3],v[2::3])])
 all0[X]=n
D=Counter();M=[]
for X,n in sorted(all0.items()):
 C=list(circ(X));assert len(C)==n
 m=[mask(i for i,z in enumerate(v)if not z)for v in X];c=[]
 for j in C:
  x=15
  for i,k in enumerate(m):
   if j>>i&1:x&=k
  c.append(x)
 h=tuple(sum(bool(x>>i&1)for x in c)for i in range(4))
 D[n,h]+=1;M.append((n,m,C,c,h))
print('source coordinate normalization dedup',len(all0),'charts',dict(sorted(Counter(n for _,n in all0.items()).items())))
print('chart short profiles',sorted(D.items()))
(P/'generic_one_big_chart_masks.json').write_text(json.dumps(M,separators=(',',':'))+'\n')
