'''Complete list of single-point real projective extensions of all rank-three five-point oriented types. Every intersection of three old secants is forced by old point incidences when there are only five old points.'''
from gale_five6_catalog import TYPES,det
from itertools import combinations,product
from math import gcd
from functools import reduce
from pathlib import Path
def norm(v):
 s=reduce(gcd,v);v=tuple(x//(s or 1)for x in v);return v if v==(0,0,0)or next(x for x in v if x)>0 else tuple(-x for x in v)
def cross(a,b):return norm((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))
def sg(x):return (x>0)-(x<0)
def run():
 out=Path('/tmp/ico_sixpoint_raw.dat');A={}
 for tag,D in TYPES.items():
  L={cross(a,b)for a,b in combinations(D,2)};R=sorted({cross(a,b)for a,b in combinations(L,2)});assert (0,0,0)not in L|set(R);P=set(R);V=set(map(norm,D));old=[sg(det(*x))for x in combinations(D,3)]
  for a,b in combinations(R,2):
   for t in (-1,1):P.add(norm(tuple(x+t*y for x,y in zip(a,b))))
  for a,b,c in combinations(R,3):
   if not det(a,b,c):continue
   for s,t in product((-1,1),repeat=2):P.add(norm(tuple(x+s*y+t*z for x,y,z in zip(a,b,c))))
  raw={}
  for q in sorted(P-V):
   if q==(0,0,0):continue
   # Normalize just the new vector orientation, whose sign may be assigned freely later.
   ss=tuple(sg(det(a,b,q))for a,b in combinations(D,2));ss=min(ss,tuple(-z for z in ss));raw.setdefault(ss,q)
  ts=0
  for ss,q in raw.items():
   M=D+[q];chi=[sg(det(*w))for w in combinations(M,3)];code=sum((v+1)*3**j for j,v in enumerate(chi));A.setdefault(code,(tag,M));ts+=1
  print(tag,'secants',len(L),'projective intersection points',len(R),'non-repeating extension sign vectors',ts)
 with out.open('w')as f:
  print(len(A),file=f)
  for chi,(tag,D)in sorted(A.items()):print(chi,tag,*(x for v in D for x in v),file=f)
if __name__=='__main__':run()
