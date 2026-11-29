"""Numerical endpoint identity after two real coplanar five-column frames.
Take a wildcard 2×2 corner anywhere in the actual native target line.
Need every three pinned ray scale positive, and at least one wildcard end."""
import json
from functools import lru_cache
from itertools import combinations
from collections import Counter
from real_rays import *
g=json.loads((P/'rank5_all_real_graphs.json').read_text())
A={(E,Z):V for _,_,V,E,Z in models((22,))}
assert len(A)==6
def sc(s):return tuple(i for i in range(30)if s>>i&1)
def negv(v):return tuple(neg(x)for x in v)
@lru_cache(None)
def supports(vv):
 out=0
 for d in range(1,len(vv)+1):
  for J in combinations(range(len(vv)),d):
   W=list(zip(*(vv[j]for j in J)))
   K=ker(W)
   if len(K)!=1:continue
   x=[sign(z)for z in K[0]]
   if min(x)>0 or max(x)<0:out|=sum(1<<j for j in J)
 return out
@lru_cache(None)
def grid(E,V,b,js,D):
 a=tuple(k for k in js if k!=b)
 assert len(a)==3
 j,=sc(D);h=[V[k]for k in a]
 T=[negv(V[k])for k in E[j]]
 ok=[]
 for d in range(3):
  R=[negv(h[k])if k==d else h[k]for k in range(3)]+T
  m=supports(tuple(R))
  if m&7==7 and m&24:ok.append((d,m))
 return ok
c=Counter();last=[]
for ig,b,D0,D1,j,F0,F1,Z,meta in json.loads((P/'t10_44_true_grid.json').read_text()):
 e=tuple(map(tuple,g[ig][0]));V=A[e,tuple(Z)]
 assert all(len(f)==4 for f,m in F0+F1)
 a=[(f,D,k)for f,D in F0 if (k:=grid(e,V,b,tuple(f),D0^D))]
 z=[(f,D,k)for f,D in F1 if (k:=grid(e,V,b,tuple(f),D1^D))]
 c[bool(a),bool(z)]+=1
 if a and z:last.append((ig,b,D0,D1,j,a,z,Z))
print('true 2×2 positive scale and one-off native line test',dict(c),'remain',len(last),flush=True)
(P/'t10_44_after_exact_grid.json').write_text(json.dumps(last,separators=(',',':'))+'\n')
