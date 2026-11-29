"""Independent exact reverse extension by rectangle edges; no mod sieve,
no kernel calls for 4-combinations; both counts and masks verified."""
from real_rays import *
from itertools import combinations,permutations
from collections import Counter,defaultdict
import json
from math import comb
V0=list(zip(*data0()[0]));p=ref(list(reversed(V0)))[0];assert len(p)==4;V=[tuple(q[i]for i in p)for q in V0]
E=(Q(1),Q(0))
def dot(a,b):return sumq(mul(x,y)for x,y in zip(a,b))
def norm(v):
  q=next(a for a in v if a!=O);return tuple(div(a,q)for a in v)
M={norm(v):j for j,v in enumerate(V)};assert len(M)==30

def minor(a,b,c,R):
 i,j,k=R
 return sumq((mul(a[i],sub(mul(b[j],c[k]),mul(b[k],c[j]))),mul(a[j],sub(mul(b[k],c[i]),mul(b[i],c[k]))),mul(a[k],sub(mul(b[i],c[j]),mul(b[j],c[i])))))

R=[tuple(j for j in range(4)if j!=i)for i in range(4)];G={};T=[]
for i,j,k in combinations(range(30),3):
 a,b,c=(V[z]for z in (i,j,k));F=[minor(a,b,c,r)for r in R];assert any(x!=O for x in F)
 N=[v if u%2==0 else neg(v) for u,v in enumerate(F)]
 u=next(x for x,z in enumerate(F)if z!=O)
 for l in range(k+1,30):
  if dot(V[l],N)!=O:continue
  J=(i,j,k,l);Q=[minor(*(V[a]for a in J if a!=b),R[u])for b in J]
  p0=[z if t%2==0 else neg(z)for t,z in enumerate(Q)];assert sum(sign(z)>0 for z in p0)==2 and sum(sign(z)<0 for z in p0)==2
  assert all(dot(p0,[V[a][z]for a in J])==O for z in range(4))
  G[J]=p0
assert len(G)==2235
R0=defaultdict(set)
for J,sg in G.items():
 for a,b,c,d in permutations(range(4)):
  if sign(sg[a])!=sign(sg[d]) or sign(sg[b])==sign(sg[a]):continue
  h={z:div(sg[z]if sign(sg[z])==sign(sg[a])else neg(sg[z]),sg[a])for z in range(4)}
  x,y,z,w=(J[i]for i in (a,b,c,d));R0[x,y,h[b]].add((z,w,h[c],h[d]))
def plus(x,y):return tuple(sumq((a,b))for a,b in zip(x,y))
def sub0(x,y):return tuple(sub(a,b)for a,b in zip(x,y))
def ml(x,t):return tuple(mul(t,v)for v in x)
def canon24(Z):
 T=tuple(sorted(zip(*Z)));U=tuple(sorted(tuple(reversed(a))for a in zip(*Z)));return min(T,U)
P3=tuple(permutations(range(3)))
def canon33(z):return min(tuple(z[r[i]][c[j]]if not t else z[c[j]][r[i]]for i in range(3)for j in range(3))for r in P3 for c in P3 for t in range(2))
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
def pure(J):
 for e in J:
  u,v=K[e];C={u};n=0
  while n!=len(C):
   n=len(C)
   for j in J:
    if j!=e and C.intersection(K[j]):C.update(K[j])
  if v not in C:return False
 return True

C23={};T=Counter()
for (a,c,C0),Z in R0.items():
 if len(Z)<2:continue
 for (b,d,B,D),(e,f,E0,F) in combinations(sorted(Z),2):
  J=(a,b,e,c,d,f)
  if len(set(J))<6:continue
  j=tuple(sorted(J))
  if not pure(j):continue
  k=canon24((J[:3],J[3:]))
  if k in C23:continue
  C23[k]=(j,[(q,q0)for q,q0 in zip((J[:3],J[3:]),((E,B,E0),(C0,D,F)))])
print('pure native 2x3 direct exhaustive layouts',len(C23),'receiver sets',len({j for j,v in C23.values()}),flush=True)
out=[]
for k,(j,w)in C23.items():
 T[len(ref([V[z]for z in j])[0])]+=1
 out.append((j,[(q,[[str(a),str(b)]for a,b in x])for q,x in w]))
print('physical whole W direct 2x3 rank hist',dict(T),flush=True)
(P/'t11_grid_all_direct_six_pure.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
