"""Last rank-one-residual planar assignments: exact consistency + candidate nonnegative primal/dual for numerical local factors using the inverse 3D affine map. Nonnegative-affine coordinate allowed to split into all generating facet slacks; no equality or positivity strengthening for optional entries."""
from positive_orbits import *
from construct_ico import U,diff,cross,dot,neg,add
from residual_screen import div
from gale_partial_deformation import info
from gale_full_vertex_space import ker
from verify_full_vertex_cover import dotq
from left_fiber import ref
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
from functools import lru_cache
import json,numpy as np
from scipy.optimize import linprog
S,B,A,K=info();W=list(zip(*ker(A)))
@lru_cache(None)
def allowed(J):
 z=0
 for j in J:z|=B[j]
 P=ker([W[i]for i in range(32)if z>>i&1]);return [tuple(dotq(w,h)for w in W)for h in P]
@lru_cache(None)
def facets(D):
 V=[vs[i]for i in D];F=set();assert len(ref([[*q,U]for q in V])[0])==4
 for a,b,c in combinations(range(6),3):
  N=cross(diff(V[b],V[a]),diff(V[c],V[a]));z=[dot(N,diff(q,V[a]))for q in V];fs=[sign(t)for t in z]
  if max(fs)*min(fs)<0 or not any(fs):continue
  h=next(t for t in z if t!=O);F.add(tuple(div(k,h)for k in z))
 return F
def assess(D,C):
 forms=[];blocks=[];marks=[]
 for i in range(6):
  J=tuple(sorted(D[j]for e,j in C if e>>i&1));mask=sum(1<<j for j,u in enumerate(D)if u in J);basis=allowed(J);F=[w for w in facets(D)if all(w[h]==O for h in range(6)if not(mask>>h&1))]
  assert F and all(any(w[h]!=O for w in F)for h in range(6)if mask>>h&1)
  for w in F:
   forms.extend([[mul(y,x)for y in w for x in b]for b in basis]);blocks.append(basis)
  marks.append((len(F),len(basis)))
 v=tuple(S[f][j]for j in D for f in range(32));M=[[*z,b]for z,b in zip(zip(*forms),v)];p,J=ref(M);n=len(forms)
 if n in p:return 'linear',marks
 free=[a for a in range(n)if a not in p];v0=[J[p.index(h)][-1]if h in p else O for h in range(n)];N=[[neg(J[p.index(h)][a])if h in p else U if h==a else O for a in free]for h in range(n)]
 zero=True;sf=[];sm=[];off=0
 for F in blocks:
  for r in range(32):
   a=[v[r]for v in F];b=dotq(a,v0[off:off+len(a)]);sf.append(b);sm.append([dotq(a,[w[k]for w in N[off:off+len(a)]])for k in range(len(free))])
  off+=len(F)
 if not free:return ('exact nonnegative SAT'if all(sign(t)>=0 for t in sf)else 'negative'),marks
 # Only feasibility as a scout until exact dual replay is constructed; an exact free=0 answer may already resolve all cases.
 T=np.asarray([[fl(u)for u in r]for r in sm]);v=np.asarray([fl(u)for u in sf]);L=linprog(np.zeros(len(free)),A_ub=-T,b_ub=v,bounds=(None,None),method='highs')
 if L.success and all(sign(x)>=0 for x in sf):return 'exact nonnegative SAT',marks
 return ('LP-SAT pending'if L.success else 'LP-UNSAT pending'),marks
def run():
 count=Counter()
 for l in (here/'gale_six_failure_plane.log').read_text().splitlines():
  a=l.split()
  if not a or a[0]!='EMBED':continue
  d=tuple(map(int,a[2:8]));C=tuple((int(v.split(':')[0]),int(v.split(':')[1]))for v in a[8:])
  if max(v.bit_count()for v,j in C)<3:continue
  s,m=assess(d,C);count[s]+=1;print(s,d,C,m,flush=True)
 print('surviving-planar three-slot case summary',dict(count),flush=True)
if __name__=='__main__':run()
