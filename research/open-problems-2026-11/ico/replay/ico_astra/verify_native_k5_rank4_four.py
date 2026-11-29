"""Independent via exterior products: exhaustive convex-compatible 4x5 grids on 20 fixed vertices. Underlying exact intrinsic body is verified by verify_native_k5_rank4_polytope.py. Do not discard a *real projective grid* just because it is not convex."""
from itertools import combinations,product
from collections import defaultdict
from pathlib import Path
from residual_screen import *
import json
p=Path(__file__).resolve().parent;t=p/'nativeGraph';s=[[tuple(x)for x in r]for r in json.load((t/'K5rank4_poly.json').open())['matrix']];b=[]
for r in reversed(s):
 if not b or matrix_rank(b+[r])>len(b):b.append(r)
assert len(b)==4;P=tuple(zip(*b));n=len(P);assert n==20;E=list(combinations(range(n),2));EI={a:i for i,a in enumerate(E)};g=[set()for i in E];Q4=set()
def wedge(a,b,c):
 return [mul(((-1)**j,0),dot(a[:j]+a[j+1:],cross(b[:j]+b[j+1:],c[:j]+c[j+1:])))for j in range(4)]
for i,j,k in combinations(range(n),3):
 w=wedge(P[i],P[j],P[k]);assert any(x!=O for x in w)
 for l in range(k+1,n):
  if dot(w,P[l])!=O:continue
  Q4.add((i,j,k,l))
  for a,b0,c,d in((i,j,k,l),(i,k,j,l),(i,l,j,k)):
   u,v=EI[a,b0],EI[c,d];g[u].add(v);g[v].add(u)
def extend(q,need):
 if not need:yield ();return
 for u in sorted(q):
  a=q&g[u];a={i for i in a if i>u}
  if len(a)>=need-1:
   for B in extend(a,need-1):yield (u,*B)
rows=defaultdict(set);cnt=0
for v in range(1,n):
 e=EI[0,v]
 for four in extend(g[e],4):
  pair=[E[u]for u in four];cnt+=1
  for signs in product((0,1),repeat=4):
   w=sorted([(0,v)]+[a[::-1]if t else a for a,t in zip(pair,signs)]);rr,cc=zip(*w);rows[rr].add(cc)
GRID=set()
for base,Z in rows.items():
 if len(Z)<3:continue
 A={u:set()for u in Z}
 for a,b0 in combinations(Z,2):
  if set(a)&set(b0):continue
  if all(tuple(sorted((a[i],b0[i],a[j],b0[j])))in Q4 for i,j in combinations(range(5),2)):A[a].add(b0);A[b0].add(a)
 for a in A:
  for b0 in A[a]:
   for c in A[a]&A[b0]:GRID.add((base,*sorted([a,b0,c])))
assert (len(Q4),cnt,len(GRID))==(495,280,1);G=next(iter(GRID));print('PASS all native quartet coplanarity (495), 280 rooted complete five-pair sets, one and only one full 4x5 chart up to row/column order.',flush=True)
C=[]
for r in range(1,4):
 for u in range(1,5):
  for j in range(4):
   w=[O]*20
   for v,k,a in((0,0,1),(r,u,1),(r,0,-1),(0,u,-1)):i=G[v][k];w[i]=mul((a,0),P[i][j])
   C.append(w)
assert matrix_rank(C)==19;A=[r[:]for r in C];pv=[];ix=0
for j in reversed(range(20)):
 h=next((i for i in range(ix,len(A))if A[i][j]!=O),None)
 if h is None:continue
 A[ix],A[h]=A[h],A[ix];v=A[ix][j];A[ix]=[div(x,v)for x in A[ix]]
 for k in range(len(A)):
  if k!=ix and A[k][j]!=O:
   v=A[k][j];A[k]=[sub(x,mul(v,z))for x,z in zip(A[k],A[ix])]
 pv.append(j);ix+=1
u,=set(range(20))-set(pv);sol=[O]*20;sol[u]=U
for i,j in enumerate(pv):sol[j]=neg(A[i][u])
assert all(dot(w,sol)==O for w in C)and sorted([tuple(sorted(set(sign(sol[j])for j in r)))for r in G])==[(-1,),(-1,),(1,),(1,)];print('PASS exact rank19 and unique nonzero homogeneous scale has two all-positive and two all-negative rows. A convex 4D nine-source section needs ALL scales positive, so is impossible. Polar has 22>20 true vertices, impossible as well. Width9 not yet decided.',flush=True)
