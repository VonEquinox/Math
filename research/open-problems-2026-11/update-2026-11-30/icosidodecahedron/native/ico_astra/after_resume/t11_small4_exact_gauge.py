"""Exact gauge for the calibrated small native 2x2; use affine box vertices
and strict really-active K6 row tests. Excludes both raw opposite banks jointly."""
from real_rays import *
from original_eleven_cone_game import A
from itertools import combinations,product
from collections import Counter
from fractions import Fraction as F
import json
S=list(zip(*data0()[0]));P0=ref(S)[0];V=[tuple(v[j]for j in P0)for v in S];I=(F(1),F(0))
def ii(x):return [j for j in range(x.bit_length())if x>>j&1]
def dot(x,y):return sumq(mul(a,b)for a,b in zip(x,y)if a!=O and b!=O)
def A0(v):return tuple(dot(v,[(x,0)for x in r])for r in A)
def plus(a,b):return tuple(sumq((x,y))for x,y in zip(a,b))
def sub0(a,b):return tuple(sub(x,y)for x,y in zip(a,b))
def ml(a,z):return tuple(mul(x,z)for x in a)
def amin(a,b):return a if sign(sub(a,b))<=0 else b
def calc(q,f,verify=False):
 J=ii(f);B=ker(list(zip(*(V[j]for j in J))));assert len(B)==1 and len(J)==4
 b=B[0];r=[i for i,x in enumerate(b)if sign(x)==sign(b[0])];s=[i for i,x in enumerate(b)if sign(x)!=sign(b[0])];assert len(r)==len(s)==2
 W0=[ml(S[J[i]],div(b[i]if i in r else neg(b[i]),b[0]))for i in (*r[:1],*s,*r[1:])]
 a,b,c,d=W0;assert plus(a,d)==plus(b,c)
 y=[tuple(map(amin,a,c)),tuple(map(amin,b,d))];h=[sub0(a,y[0]),sub0(c,y[0])]
 u=tuple(map(amin,*y));B0=[i for i,x in enumerate(u)if x!=O];g=A0(h[0]);assert A0(h[1])==g
 L=[]
 for j,R in enumerate(A):
  if q>>j&1:continue
  L.append([*((R[i],0)for i in B0),g[j]])
 p,R=ref(L)
 if len(B0) in p:return 'affine inconsistency'
 E=[i for i in range(len(B0))if i not in p];v=[O]*(len(B0))
 if len(E)>5:
  return 'too many free'  # safe retain; these could run exact LP separately
 # Inner projective gauge representation b0_i + sum K_i z. Every compact
 # feasible gauge polytope has a vertex, determined by at least |E| coordinate
 # bounds with independent images. Test every such equality system exactly.
 K=[[I if j==i else O for j in E]for i in range(len(B0))]
 for j,w in zip(p,R):
  v[j]=neg(w[-1]);K[j]=[neg(w[i])for i in E]
 rneed=q;feas=False
 def test(Z):
  X=[sumq((c,dot(z,Z)))for c,z in zip(v,K)]
  if any(sign(x)<0 or sign(sub(u[b],x))<0 for x,b in zip(X,B0)):return
  nonlocal feas,rneed
  feas=True
  for j in ii(rneed):
   if sumq((g[j],dot(tuple((A[j][i],0)for i in B0),X)))!=O:rneed^=(1<<j)
 if not E:test([])
 else:
  for jj in combinations(range(len(B0)),len(E)):
   if any(not any(x!=O for x in K[j])for j in jj):continue
   for s in product((0,1),repeat=len(E)):
    L=[[*K[j],sub(u[B0[j]]if c else O,v[j])]for j,c in zip(jj,s)]
    e,F0=ref(L)
    if e==list(range(len(E))):test([h[-1]for h in F0])
    if not rneed:return 'live'
 return 'live' if not rneed else 'forced active zero' if feas else 'box empty'
if __name__=='__main__':
 D=json.loads((P/'t11_grid_8_pure_plane_candidates.json').read_text());crit=Counter();Z=[]
 for q,f,m,J,U in D:
  if (q,f) not in Z:Z.append((q,f))
 print('all coplanar proper carriers',len(D),'distinct mask pairs',len(Z),flush=True)
 live=set()
 for q,f in Z:
  w=calc(q,f);crit[w]+=1
  if w in ('live','too many free'):live.add((q,f))
 print('true small 2x2 joint raw Qphi gauge',dict(crit),'exact potentially live',sorted(live),flush=True)
 (P/'t11_grid_8_pure_plane_after_small4.json').write_text(json.dumps([c for c in D if tuple(c[:2])in live],separators=(',',':'))+'\n')
