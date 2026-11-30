#!/usr/bin/env python3
"""Exact outside-four native flow and geometric K2,3 carrier inventories for h6/g5."""
import argparse,json,hashlib,math
from collections import Counter
from itertools import combinations,permutations,product
p=argparse.ArgumentParser()
for x in ('native','sym'):p.add_argument(x)
p.add_argument('--reverse',action='store_true');a=p.parse_args()
E=json.load(open(a.native))['edge'];P=json.load(open(a.sym))['permutations']
G=list(range(30));G=G[::-1] if a.reverse else G
def rankF(v):
 p=list(range(6))
 def f(i):
  while i!=p[i]:i=p[i]
  return i
 n=0
 for x in v:
  i,j=map(f,E[x])
  if i!=j:p[i]=j;n+=1
 return n
M={}
for s in combinations(G,4):
 L=tuple(sorted(s));r0=rankF(L)
 if r0!=2 or any(rankF(L[:i]+L[i+1:])<r0 for i in range(4)):continue
 b=list(range(4))
 for i,j in combinations(range(4),2):
  if rankF(tuple(x for t,x in enumerate(L) if t!=i and t!=j))<r0:
   t,v=b[i],b[j];b=[t if x==v else x for x in b]
 if max(b.count(i) for i in range(4))>2:continue
 M[L]=sorted(tuple(sorted(L[i] for i,x in enumerate(b) if x==j)) for j in sorted(set(b)))
assert len(M)==345
A={L:C for L,C in M.items() if min(tuple(sorted(p[i] for i in L)) for p in P)==L}
S=tuple(range(6))
def ep(f):return (f//3,2+f%3)
D=[(i,) for i in S]+[L for L in combinations(S,2) if L[0]//3==L[1]//3 or L[0]%3==L[1]%3]
H=set()
for B in combinations(D,4):
 if len({j for q in B for j in q})<sum(map(len,B)):continue
 X=[{i for k in u for i in ep(k)} for u in B]
 if any(len(s&t)>1 for s,t in combinations(X,2)):continue
 H.add(tuple(sorted(B)))
def cf(B):
 return min(tuple(sorted(tuple(sorted(3*r[i//3]+q[i%3] for i in u)) for u in B)) for r in permutations(range(2)) for q in permutations(range(3)))
C=sorted({cf(B)for B in H})
T=dict(physical=len(M),shapeProfiles=sorted(Counter(tuple(map(len,x)) for x in M.values()).items()),physicalOrbits=len(A),
   cellInventories=len(H),cellOrbits=len(C),cells=C,
   native=[(L,C) for L,C in sorted(A.items())])
print(json.dumps(T,separators=(',',':')))
