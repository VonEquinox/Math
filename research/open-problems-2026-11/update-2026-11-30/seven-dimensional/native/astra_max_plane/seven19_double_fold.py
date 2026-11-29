"""A 17-sheet five-dimensional 7-cover after merging any two true cuts must retain at least 6 forced cut rows in every maximization."""
from pathlib import Path
from functools import cache
from itertools import permutations,combinations
import numpy as np
P=Path(__file__).parent
@cache
def catalog():
 R=set();F=P.parent/'astra_clifton4/real_orbits5.tsv'
 for l in F.read_text().splitlines():
  d,*v,_=map(int,l.split());a=tuple(sorted(v+[2*d-sum(v)]));R.add((d,a))
 Q=np.array([[(s>>i)&1 for i in range(6)]for s in range(1,32)]);X=[]
 for d,a in R:
  if a==(0,0,0,0,1,1):continue
  for v in set(permutations(a)):
   z=Q@v==d;X.append(sum(1<<j for j,x in enumerate(z)if x))
 V=np.array(X,dtype=np.int64);assert len(np.unique(V))==2614;return V
@cache
def cls(d,a):
 z=[0]
 for c in a[:5]:z+=[p+c for p in z]
 m=sum(1<<j for j,s in enumerate(z[1:])if s==d);return (2 if not m else int(not np.any((catalog()&m)==m)))
@cache
def merged(e,f):
 sc=[{i} for i in range(8)]
 for i,j in (e,f):
  bi=next(b for b in sc if i in b);bj=next(b for b in sc if j in b);sc.remove(bi);sc.remove(bj);sc.append(bi|bj)
 return tuple(tuple(sorted(a))for a in sc)
def c5(v,E):
 d,*a=v
 return [cls(d,tuple(sorted(sum(a[j]for j in B)for B in merged(e,f))))for e,f in combinations(E,2)]
