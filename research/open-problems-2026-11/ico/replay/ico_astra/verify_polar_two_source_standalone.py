"""Primary-independent polar chord census. Original P comes from Euclidean edge centers and facet triples over Z[sqrt5]. Polar projective lines are kernel rows of 3x3 minors; meet lines without spatial cross products, including t=1 at infinity."""
from audit_minkowski_from_icosahedron import V,F,Z,plus,minus,times,sgn,dot
from collections import Counter,defaultdict
from itertools import combinations
from functools import reduce
from math import gcd
I=(1,0)
def norm(v):
 w=next(t for t in v if t!=Z);c=(w[0],-w[1]);r=[times(t,c)for t in v];g=gcd(*(a for t in r for a in t));g*=1 if next(t for t in r if t!=Z)[0]>0 else -1
 return tuple((a//g,b//g)for a,b in r)
P=list(V)
X=[tuple(f)+tuple([a])for f,a in F.values()];assert len(X)==32 and all(sgn(x[3])>0 for x in X)
# Using raw homogeneous X (not affine normalization): d=H X-N Y, H*N>0 is the exact exterior criterion.
def forms(v,w):
 r=[]
 for i,j,k in combinations(range(4),3):
  f=[Z]*4
  for a,b,c in[(i,j,k),(j,k,i),(k,i,j)]:f[c]=minus(times(v[a],w[b]),times(v[b],w[a]))
  if any(t!=Z for t in f):r.append(f)
 return r
def val(f,v):return reduce(plus,map(times,f,v),Z)
L=list(combinations(range(32),2));F0=[forms(X[i],X[j])for i,j in L];T=defaultdict(set)
for j,(u,v)in enumerate(L):
 A=F0[j];G=[[val(f,x)for x in X]for f in A]
 for ii in range(j):
  x,y=L[ii]
  if len({u,v,x,y})!=4:continue
  t=next((h for h in G if h[x]!=Z or h[y]!=Z),None);assert t is not None
  N,H=t[x],t[y]
  if sgn(times(H,N))<=0 or any(times(h[x],H)!=times(h[y],N)for h in G):continue
  d=norm(tuple(minus(times(H,a),times(N,b))for a,b in zip(X[x],X[y])));T[d].update([L[j],L[ii]])
C=Counter(len(v)for v in T.values());assert C=={2:1470,3:60,4:190,6:24,7:10,11:6,12:15}
G={d for d,t in T.items()if len(t)==12};assert G=={norm(v+(Z,))for v in P};assert all(d[3]==Z for d,v in T.items()if len(v)>=11)
# Original physical facets are now represented by original vertices as covectors on the polar. Using h-dot(v,x)>=0.
native=[tuple(minus(Z,z)for z in v)+(I,)for v in P];IC=[[i for i,f in enumerate(native)if val(f,x)==Z]for x in X];assert Counter(map(len,IC))=={3:20,5:12}
H=Counter()
for d,e in T.items():
 if len(e)<11:continue
 assert len(e)*2==len({i for edge in e for i in edge})
 S=[sgn(val(f,d))for f in native];n=sum(min(S[i]for i in ic)>=0 or max(S[i]for i in ic)<=0 for ic in IC)
 H[len(e),n]+=1
assert H=={(11,32):6,(12,24):15};c=[max(min(2*q,q+11,32),min(2*q,q+12,24))for q in range(1,33)];assert c==[2*q if q<=12 else min(32,q+11) for q in range(1,33)]
print('PASS independent polar primitive line minor intersections and all real possible multi-contact poles: multiplicities',sorted(C.items()),'>=11 all ideal, 15 high poles exactly the original 15 vertex directions, all 11/32 and 12/24 eligible.',sorted(H.items()),'sharp Cpolar(2,q)',c,flush=True)
