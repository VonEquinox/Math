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
C24={};C33={};T=Counter()
for (a,c,C0),Z in R0.items():
 if len(Z)<3:continue
 for (b,d,B,D),(e,f,E0,F),(g,h,G0,H0) in combinations(sorted(Z),3):
  J=(a,b,e,g,c,d,f,h)
  if len(set(J))<8:continue
  k=canon24((J[:4],J[4:]));j=tuple(sorted(J))
  if k in C24:continue
  C24[k]=(j,[(q,q0)for q,q0 in zip((J[:4],J[4:]),((E,B,E0,G0),(C0,D,F,H0)))])
print('native 2x4 direct exhaustive layouts',len(C24),'receiver sets',len({j for j,v in C24.values()}),flush=True)
for (a,b,B),Z in R0.items():
 for c,d,C0,D in Z:
  if b>c:continue
  for e,f,E0,F in Z:
   if len({a,b,c,d,e,f})!=6:continue
   for g,h,G0,H0 in R0[a,c,C0]:
    J=(a,b,g,c,d,h,e,f)
    if len(set(J))<8:continue
    k=canon33((J[:3],J[3:6],(*J[6:],-1)))
    if k in C33:continue
    miss=sub0(plus(ml(V0[e],E0),ml(V0[g],G0)),V0[a])
    if any(sign(x)<0 for x in miss) or all(x==O for x in miss):continue
    j=tuple(sorted(J));C33[k]=(j,[(q,q0)for q,q0 in zip((J[:3],J[3:6],J[6:]),((E,B,G0),(C0,D,H0),(E0,F)))])
print('native 3x3 direct 8-of-9 exhaustive layouts',len(C33),'receiver sets',len({j for j,v in C33.values()}),flush=True)
out=[]
for d in (C24,C33):
 for k,(j,w)in d.items():
  p=pure(j);T[len(w),p,len(ref([V[z]for z in j])[0])]+=1
  out.append((j,p,[(q,[[str(a),str(b)]for a,b in x])for q,x in w]))
print('physical whole W direct grids shape/pure/rank hist',dict(T),flush=True)
(P/'t11_grid_all_direct_eight.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
