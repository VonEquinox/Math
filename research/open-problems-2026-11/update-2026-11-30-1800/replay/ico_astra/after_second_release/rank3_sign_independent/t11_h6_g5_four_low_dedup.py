#!/usr/bin/env python3
import argparse,itertools,json,hashlib
from functools import lru_cache
p=argparse.ArgumentParser()
for x in ('sym','angle','out'):p.add_argument(x)
a=p.parse_args();P=[tuple(z) for z in json.load(open(a.sym))['permutations']]
def mp(x,g):return sum(1<<g[i] for i in range(30) if x>>i&1)
@lru_cache(None)
def sta(m):return [p for p in P if mp(m,p)==m]
def K(x):
 m=x['m'];return m,tuple(x['T']),tuple(tuple(t) for t in x['B']),tuple(sorted(m^d for d in x['D'])),tuple(x['mode'])
@lru_cache(None)
def geom(B):
 R=[]
 for a in itertools.permutations(range(2)):
  for b in itertools.permutations(range(3)):
   p=tuple(3*a[i//3]+b[i%3] for i in range(6))
   v=[tuple(sorted(p[i] for i in s)) for s in B]
   if sorted(v)==list(B):R.append((p,tuple(B.index(t) for t in v)))
 return R
def orbit(k):
 m,T,B,D,w=k
 for p,g in geom(B):
  for u in sta(m):
   s=[-1]*4;t=[-1]*4
   for i,e in enumerate(g):
    s[e]=u[T[i]]
    t[e]=B[e].index(p[B[i][w[i]-1]])+1 if w[i] else 0
   yield m,tuple(s),B,tuple(sorted(mp(x,u) for x in D)),tuple(t)
L=[r for r in map(json.loads,open(a.angle)) if r.get('status')=='open']
S={K(x):x for x in L}
assert len(S)==len(L)
T={min(p for p in orbit(k) if p in S) for k in S}
with open(a.out,'w') as f:
 for k in sorted(T):print(json.dumps(S[k],separators=(',',':')),file=f)
print(json.dumps(dict(all=len(S),canonical=len(T),words=sum(len(S[x]['pack'])for x in T),sha256=hashlib.sha256(json.dumps(sorted(T),separators=(',',':')).encode()).hexdigest())))
