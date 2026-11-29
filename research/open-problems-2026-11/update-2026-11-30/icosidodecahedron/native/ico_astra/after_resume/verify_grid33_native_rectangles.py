"""Independent exact reverse extension by rectangle edges; no mod sieve,
no kernel calls for 4-combinations; both counts and masks verified."""
from real_rays import *
from itertools import combinations,permutations
from collections import Counter,defaultdict
import json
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
S=defaultdict(set);V0=[]
def plus(x,y):return tuple(sumq((a,b))for a,b in zip(x,y))
def sub0(x,y):return tuple(sub(a,b)for a,b in zip(x,y))
def ml(x,t):return tuple(mul(t,v)for v in x)
for J,sg in sorted(G.items()):
 for a,b,c,d in permutations(range(4)):
  if sign(sg[a])!=sign(sg[d]) or sign(sg[b])==sign(sg[a]):continue
  h={z:div(sg[z]if sign(sg[z])==sign(sg[a])else neg(sg[z]),sg[a])for z in range(4)}
  x,y,z,w=(J[i]for i in (a,b,c,d));S[x,y,h[b]].add((z,w,h[c],h[d]))
  if a==0 and b<c:V0.append((x,y,z,w,h[b],h[c],h[d]))
assert len(V0)==2235
C=set();n=0;layouts=defaultdict(set);rawfreq=Counter()
P3=tuple(permutations(range(3)))
def canon(z):
 return min(tuple(z[r[i]][c[j]] if not t else z[c[j]][r[i]] for i in range(3)for j in range(3))for r in P3 for c in P3 for t in range(2))
for a,b,c,d,B,C0,D in V0:
 for e,f,E0,F in S[a,b,B]:
  if min(e,f)<a or len({a,b,c,d,e,f})!=6:continue
  for g,h,G0,H0 in S[a,c,C0]:
   if min(g,h)<a or len({a,b,c,d,e,f,g,h})!=8:continue
   z=sub0(plus(ml(V[e],E0),ml(V[g],G0)),V[a]);if0=next((i for i,y in enumerate(z)if y!=O),None)
   if if0 is None:continue
   k=M.get(norm(z),-1)
   if k<=a or k in {b,c,d,e,f,g,h}:continue
   u=div(z[if0],V[k][if0]);
   if sign(u)<=0:continue
   assert ml(V[k],u)==z
   n+=1;rowset=tuple(sorted((a,b,c,d,e,f,g,h,k))); C.add(rowset);rawfreq[rowset]+=1
   layouts[rowset].add(canon(((a,b,g),(c,d,h),(e,f,k))))
D0=json.loads((P/'t11_grid33_all_projective_direct.json').read_text());old={tuple(J)for J,_,_ in D0};assert old==C and n==1080 and len(C)==270
assert set(rawfreq.values())=={4} and all(len(x)==1 for x in layouts.values())
assert all(canon(tuple(map(tuple,w))) in layouts[tuple(J)]for J,_,w in D0)
print('PASS all exact native rectangles (2235), reverse extension canonical layouts (1080), independently matched same literal 270 nine sets',flush=True)
print('PASS each of 270 receiver sets has exactly one layout hash under row/column permutations and transposition, and exactly four distinct minimum-base presentations',flush=True)
