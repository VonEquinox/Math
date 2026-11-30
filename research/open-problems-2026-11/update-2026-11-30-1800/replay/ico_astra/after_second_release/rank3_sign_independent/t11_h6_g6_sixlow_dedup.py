#!/usr/bin/env python3
"""Actual S-preserving marked-pair orbit quotient of the complete six-outside support atlas."""
import argparse,json,glob,hashlib
from functools import lru_cache
p=argparse.ArgumentParser()
for q in ('sym','atlas','out'):p.add_argument(q)
a=p.parse_args();H=json.load(open(a.sym))['permutations']
@lru_cache(None)
def mp(x,g):return sum(1<<g[i] for i in range(30) if x>>i&1)
@lru_cache(None)
def stab(m,p):return [u for v in H if mp(m,u:=tuple(v))==m and tuple(sorted(u[j] for j in p))==p]
def key(x):
 m=x['m'];return m,tuple(x['nativePair']),tuple(x['T']),tuple(sorted(m^d for d in x['D'])),tuple(x['special']),tuple(x['mode'])
def jl():
 for p in sorted(glob.glob(a.atlas)):
  for s in open(p):
   if s.endswith('\n'):
    r=json.loads(s)
    yield from r.get('rows',[])
def cell(S):
 for row in ((0,1),) if S==(0,1) else ((0,1),(1,0)):
  for col in ((0,1,2),(1,0,2)) if S==(0,1) else ((0,1,2),(0,2,1)):
   yield tuple(row[k//3]*3+col[k%3] for k in range(6))
def variants(k):
 m,p,T,X,S,mode=k
 E=[i for i in range(6) if i not in S]
 for u in stab(m,p):
  P0=tuple(u[j] for j in T[:2]);g=tuple(sorted(mp(y,u) for y in X))
  for v in cell(S):
   D={v[j]:u[i] for j,i in zip(E,T[2:])}
   M=tuple(S.index(v[S[i-1]])+1 if i else 0 for i in mode)
   w=p+tuple(D[j] for j in E)
   yield m,p,w,g,S,M if P0==p else M[::-1]
K={key(x) for x in jl()}
R={min(y for y in variants(k) if y in K) for k in K}
W=set()
with open(a.out,'w') as out:
 for q in jl():
  k=key(q)
  if k in R and k not in W:
   W.add(k);out.write(json.dumps(q,separators=(',',':'))+'\n')
assert W==R
print(json.dumps(dict(all=len(K),kept=len(R),digest=hashlib.sha256(json.dumps(sorted(R),separators=(',',':')).encode()).hexdigest())))
