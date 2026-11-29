"""All supporting planes of the rank-four quotient in native homogeneous coordinates, tested on all 30 columns, not just sampled normals. A point on a facet edge is not counted as a native vertex unless its active original normals have rank3."""
from native_graph_k5_rank4_geometry import *
from itertools import combinations,permutations
from functools import reduce
import json
B=[S[i]for i in I];pts=list(zip(*B));T=len(pts);assert T==30 and len({nm(r)for r in pts})==30 and matrix_rank(B)==4
def det(a):
 if len(a)==1:return a[0][0]
 r=O
 for j,x in enumerate(a[0]):
  if x!=O:
   z=mul(x,det([v[:j]+v[j+1:]for v in a[1:]]));r=add(r,z)if j%2==0 else sub(r,z)
 return r
def per(V):
 return [mul(det([[row[k]for k in range(4)if k!=j]for row in V]),((-1)**j,0))for j in range(4)]
fac={}
for a,b,c in combinations(range(T),3):
 n0=per([pts[a],pts[b],pts[c]]);ds=[sign(dot(n0,z))for z in pts]
 if min(ds)*max(ds)<0 or not(min(ds)or max(ds)):continue
 F=frozenset(j for j,v in enumerate(ds)if not v);fac[F]=n0
V=[j for j in range(T)if (s:=[r for F,r in fac.items()if j in F]) and matrix_rank(s)>=3];extset=set(V);rowF={frozenset(v)for v in Z};CS=Counter(len(set(f)&extset)for f in fac);deg=Counter(sum(j in f for f in fac)for j in V);print('FULL EXACT HULL native extreme points',len(V),'facets',len(fac),'declared inequalities',len(rowF),'present',len(rowF&fac.keys()),'vertex degrees',dict(deg),'facet polygon sizes',dict(CS),'genuine facet masks missing or redundant',sorted(rowF-fac.keys()),sorted(fac.keys()-rowF),flush=True)
E=sorted({tuple(sorted(F&G&extset))for F,G in combinations(fac,2)if len(F&G&extset)==2});assert len(E)==40
adj=Counter();forIG=[]
for f,g in combinations(fac,2):
 if len(f&g&extset)==2:adj[tuple(sorted((len(f&extset),len(g&extset))))]+=1
fa5=[f for f in fac if len(f&extset)==5];cap=set.union(*(set(k)for k in fa5));eq=extset-cap;bound={a:sum(len(f&extset)==3 for f in fac if a in f)for a in eq};print('facet adjacency edge counts',dict(adj),'pentagons/equator counts',len(cap),len(eq),'triangle incidence on middle',bound)
for u in set(range(30))-extset:
 own=[f for f in fac if u in f];edge=set.intersection(*(set(f)&extset for f in own));print('redundant target column',X['columns'][u],'lies in unique outer edge',tuple(sorted(X['columns'][j]for j in edge)),'number original facets',len(own)) if len(edge)!=2 else None
