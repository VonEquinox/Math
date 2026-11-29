from itertools import combinations,combinations_with_replacement,permutations,product
from collections import Counter
from pathlib import Path
import json
P=Path(__file__).resolve().parent
def incidence(F):
 return tuple(sorted(sum(1<<j for j,S in enumerate(F)if S>>i&1) for i in range(8)))
def canon(F):
 groups=[[q for q in F if q.bit_count()==d] for d in sorted({a.bit_count()for a in F})]
 return min(incidence([q for T in L for q in T])for L in product(*(permutations(G)for G in groups)))
def hset(m,n):
 return {tuple((a>b)-(a<b)for a in S for b in T)for S in combinations_with_replacement(range(m+n),m)for T in combinations_with_replacement(range(m+n),n)}
def facets(m,n,H):
 V=[(1<<(i//n))|(1<<(m+i%n))for i in range(m*n)]
 W=[r for h,r in zip(H,V)if h==0]
 for i,j in combinations(range(m*n),2):
  if H[i]*H[j]!=-1:continue
  if i//n==j//n or i%n==j%n:W.append(V[i]|V[j])
 if not any(h==1 for h in H)or not any(h==-1 for h in H)or len(W)!=8:return None
 F={sum(1<<i for i,v in enumerate(W)if not(v>>j&1))for j in range(m+n)}
 F={x for x in F if 3<=x.bit_count()<8}
 if len(F)!=6:return None
 return sorted(F)
types={}
for m,n in ((2,4),(3,3)):
 T={}
 for H in hset(m,n):
  q=facets(m,n,H)
  if q is None:continue
  c=canon(q)
  T.setdefault(c,sorted(t.bit_count()for t in q))
 types[m,n]=T
 print('proper additive 8-contact slice facet types',m,n,len(T),list(T.values()),flush=True)
C=Counter();Z=[]
for l in (P/'t11_grid_8_native_geometry_candidates.dat').open():
 s,k,*F=map(int,l.split());C['native pure all']+=1
 if k!=6:continue
 r=[i for i in range(30)if s>>i&1];a=[sum(1<<j for j,i in enumerate(r)if d>>i&1)for d in F];H=canon(a)
 for t,T in types.items():
  if H in T:C[t]+=1;Z.append((t,s))
print('compare true pure hull with proper section of 3x3 or 2x4, upper candidates',dict(C),flush=True)
(P/'t11_grid_8_slice_type_candidates.json').write_text(json.dumps(Z,separators=(',',':'))+'\n')
