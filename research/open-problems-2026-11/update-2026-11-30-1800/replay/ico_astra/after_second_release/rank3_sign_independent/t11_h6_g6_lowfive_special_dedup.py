#!/usr/bin/env python3
"""Exact H3, color-preserving exterior relabeling, and H raw-slot renaming."""
import argparse,json,hashlib
from functools import lru_cache
p=argparse.ArgumentParser()
for z in ('sym','input','out'):p.add_argument(z)
a=p.parse_args();H=json.load(open(a.sym))['permutations']
def fmask(m,p):return sum(1<<p[j] for j in range(30) if m>>j&1)
def key(r):
 return (r['m'],tuple(r['T']),tuple(sorted(r['groups'])),tuple(r['special']),r['rawH'],r['mode'])
def rows():
 for l in open(a.input):
  if not l.endswith('\n'):continue
  q=json.loads(l)
  if 'T' in q:yield q,l
@lru_cache(None)
def stable(m):return [p for p in H if fmask(m,p)==m]
def local(S):
 for row in ((0,1),) if S==(0,1) else ((0,1),(1,0)):
  for col in ((0,1,2),(1,0,2)) if S==(0,1) else ((0,1,2),(0,2,1)):
   yield tuple(row[j//3]*3+col[j%3] for j in range(6))
def variants(k):
 m,T,g,S,q,mode=k
 J=[i for i in range(6) if i not in S];old=dict(zip(J,T[1:]))
 for p in stable(m):
  groups=tuple(sorted(fmask(x,p) for x in g))
  for h in local(S):
   z={h[i]:p[j] for i,j in old.items()}
   t=(p[T[0]],)+tuple(z[i] for i in J)
   s=S.index(h[S[mode-1]])+1 if mode else 0
   yield m,t,groups,S,q,s
A={key(r) for r,l in rows()}
C={k:min(t for t in variants(k) if t in A) for k in A}
D=set(C.values());written=set()
with open(a.out,'w') as of:
 for r,l in rows():
  k=key(r)
  if k in D and k not in written:of.write(l);written.add(k)
assert written==D
print(json.dumps(dict(all=len(A),retained=len(D),depth=hashlib.sha256(json.dumps(sorted(D),separators=(',',':')).encode()).hexdigest())))
