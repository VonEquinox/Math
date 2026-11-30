#!/usr/bin/env python3
"""Reduce exact still-open six-mark charts by checked physical S symmetry and unused-label reindexing."""
import argparse,itertools,json,collections,hashlib
from functools import lru_cache
p=argparse.ArgumentParser()
for x in ('symm','affine','out'):p.add_argument(x)
p.add_argument('--low-values');a=p.parse_args()
raw=json.load(open(a.symm));G=raw['permutations'];assert len(G)==120
B=tuple(range(6));C=list(itertools.combinations(B,3))
def key(x):
 return (x['m'],tuple(x['T']),tuple(x['groups']),tuple(sorted(map(tuple,x['five']))))
mup=lambda x,p:sum(1<<p[i] for i in range(30) if x>>i&1)
@lru_cache(None)
def sym(m):return [p for p in G if mup(m,p)==m]
@lru_cache(None)
def transf(m,T,X):
 out=[]
 for p in sym(m):
  V=[p[j] for j in T]
  if V[0]>V[1]: V[0],V[1],V[3],V[4]=V[1],V[0],V[4],V[3]
  u=[mup(g,p) for g in X];y=tuple(sorted(x for x in u if x)+[0]*u.count(0))
  for Z in itertools.permutations(range(6-u.count(0),6)):
   z=iter(Z);I=[y.index(x) if x else next(z) for x in u]
   h=[C.index(tuple(sorted(I[k] for k in r))) for r in C]
   out.append((tuple(V),y,p,h))
 return out
F=[]
for path in a.affine.split(','):
 for r in map(json.loads,open(path)):
  if r.get('status')!='ok':continue
  for x in r['remaining']:F.append({**{k:r[k] for k in ('m','T','groups')},'five':x})
K={key(x):x for x in F};assert len(K)==len(F)
out={};cert=collections.Counter()
for k,x in K.items():
 m,T,X,Q=k;c=k
 for V,Y,p,h in transf(m,T,X):
  z=(m,V,Y,tuple(sorted((p[j],h[k]) for j,k in Q)))
  if z<c and z in K:c=z
 out.setdefault(c,K[c]);cert[(c[0],c[1],c[2])]+=1
z=[out[k] for k in sorted(out)]
for i,k in enumerate(z):k['cid']=i
v=json.dumps(z,separators=(',',':'))
open(a.out,'w').write(v+'\n')
print(json.dumps(dict(all=len(K),kept=len(out),roles=len(cert),same_chart_digest=hashlib.sha256(v.encode()).hexdigest())))
