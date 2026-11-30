#!/usr/bin/env python3
"""Exceptional h6/g6 with six true outside native rows: exact necessary coflow atlases."""
import argparse,json,hashlib
from collections import Counter
from itertools import combinations
p=argparse.ArgumentParser();p.add_argument('native');p.add_argument('symmetry');p.add_argument('--reverse',action='store_true');a=p.parse_args()
E=tuple(map(tuple,json.load(open(a.native))['edge']))
assert set(E)=={(i,j) for i in range(6) for j in range(6) if i!=j}
U=tuple(reversed(range(30))) if a.reverse else range(30)
S=json.load(open(a.symmetry))['permutations'];assert len(S)==120
def rankF(q):
 g=list(range(6))
 def find(i):
  while i!=g[i]:i=g[i]
  return i
 r=0
 for j in q:
  b,c=map(find,E[j])
  if b!=c:g[b]=c;r+=1
 return r
I=tuple(range(6));CP=list(combinations(I,2))
R=[];cnt=Counter()
for q0 in combinations(U,6):
 cnt['tested']+=1
 q=tuple(sorted(q0));r=rankF(q)
 if r>3:cnt['cycleDimBelow3']+=1;continue
 if any(rankF(q[:i]+q[i+1:])<r for i in I):cnt['bridge']+=1;continue
 forced=[(i,j) for i,j in CP if rankF(tuple(t for k,t in enumerate(q) if k not in (i,j)))<r]
 def blocks(pair):
  c=list(I)
  for i,j in forced+[pair]:
   u,v=c[i],c[j]
   if u!=v:c=[u if z==v else z for z in c]
  return c
 A=[];B=[]
 for i,j in CP:
  b=blocks((i,j))
  if len(set(b))>=4:
   A.append((q[i],q[j]))
   if b.count(b[i])==2:B.append((q[i],q[j]))
 if not A:cnt['tooManyForcedIdentifications']+=1;continue
 cnt['nativeMasks']+=1;cnt['blueCases']+=len(B);cnt['redCases']+=len(A)
 R.append((q,tuple(A),tuple(B)))
K={(q,z) for q,L0,L1 in R for z in L0};L={(q,z) for q,L0,L1 in R for z in L1}
def rep(K):
 X=set()
 for q,z in K:
  g=(q,z)
  for p in S:
   h=tuple(sorted(p[j] for j in q)),tuple(sorted(p[j] for j in z))
   if h<g and h in K:g=h
  X.add(g)
 return sorted(X)
A=rep(K);B=rep(L)
print(json.dumps(dict(count=cnt,redOrbits=len(A),blueOrbits=len(B),red=A,blue=B,
  digest=hashlib.sha256(json.dumps((A,B),separators=(',',':')).encode()).hexdigest()),separators=(',',':')))
