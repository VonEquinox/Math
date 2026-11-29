"""Independent proof test: conjugate field and exact vertex-based conic alternatives.
All disjoint pure sets of 3/4 (without demanding all 6 K6 nodes) over
each actual eight-set with six physical facets; never infers optional positives."""
from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
from itertools import combinations
from collections import Counter
from fractions import Fraction as F
import json
S=data0()[0];Scol=list(zip(*S));basis=ref(Scol)[0];W=[tuple(v[i]for i in reversed(basis))for v in Scol]
Pos=[sum(1<<i for i,v in enumerate(z)if v!=O)for z in Scol]
ALL=(1<<32)-1
D=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text());F0=[*D['3'],*D['4']]
def ii(q):
 while q:
  z=q&-q;q-=z;yield z.bit_length()-1
def im(q,p):return sum(1<<p[k]for k in ii(q))
Q=[(q,F)for q,k,*F in (map(int,l.split())for l in (P/'t11_grid_8_native_geometry_candidates.dat').open())if k==6]
D0={tuple(r):i for i,r in enumerate(S)}
for cp,_ in Gp:
 rp=tuple(D0[tuple(dict(zip(cp,r))[i] for i in range(30))]for r in S)
 assert all(tuple(A[cp[j]][rp[i]] for i in range(32)) in (tuple(A[j]),tuple(-v for v in A[j]))for j in range(30))
assert len({tuple(cp)for cp,_ in Gp})==120
C=Counter();live=[]
def trim(R,f):
 F=[tuple((i,x)for i,x in enumerate(a)if x)for j,a in enumerate(A)if not f>>j&1];good=set(ii(R))
 while True:
  bad=set()
  for a in F:
   v=[(i,x)for i,x in a if i in good]
   if v and all(x==v[0][1]for i,x in v):bad.update(i for i,x in v)
  if not bad:return sum(1<<i for i in good)
  good-=bad

@lru_cache(None)
def gram(q,b):
 J=list(ii(b));w=ker([W[j]for j in reversed(J)])[0]
 D=[sumq(mul(v,x)for v,x in zip(W[j],w))for j in ii(q)]
 s=next(z for z in D if z!=O)
 z=tuple(div(t,s)for t in D);assert all(sign(t)>=0 for t in z)
 return z

@lru_cache(None)
def support_optim(q,Fs,r,mask):
 data=tuple(S[r][j]for j in ii(q))
 if all(x==O for x in data):return True
 K=list(ii(mask));B=[gram(q,Fs[j])for j in K]
 # Pointwise widened to unrestricted cone on available facets. If infeasible,
 # independent generators <=4 suffice to test every nonnegative choice.
 for m in range(min(len(B),4),0,-1):
  for w in combinations(B,m):
   p,Z=ref([(*x,y)for x,y in zip(zip(*w),data)])
   if p==list(range(m)) and all(sign(z[-1])>=0 for z in Z[:m]):return True
 return False

for q,F in reversed(Q):
 SF=[]
 for b in F:
  h=ALL
  for i in ii(q&~b):h&=Pos[i]
  SF.append(h)
 for f in reversed(F0):
  if f&q:continue
  if any((im(q,cp),im(f,cp))<(q,f) for cp,_ in Gp):continue
  k=f.bit_count();C['pair orbits',k]+=1
  R=[trim(h,f)for h in SF]
  if any(not all(any(h>>i&1 and x for i,x in enumerate(A[j]))for j in ii(f))for h in R):continue
  C['mandatory touch remains',k]+=1
  z=None
  for r in reversed(range(32)):
   mask=sum(1<<i for i,h in enumerate(R)if h>>r&1)
   if not support_optim(q,tuple(F),r,mask):z=r;break
  if z is None:
   fail=None
   for i,h in enumerate(R):
    J=list(ii(h));T=[[(A[k][r],0)for r in J]for k in range(30)if not f>>k&1];b=len(ref(T)[0])
    forced=[k for k in ii(f)if len(ref([*T,[(A[k][r],0)for r in J]])[0])==b]
    if forced:fail=(i,forced);break
   if fail:
    C['mandatory active exact rank exclusion',k]+=1
    print('last pointwise cone survivor',q,f,'one real slot necessarily zero failures',fail,flush=True)
   else:C['still live',k]+=1;live.append((q,f))
  else:C['exact coefficient-cone exclusion',k]+=1
print('independent 8-factor proper pure hull',dict(C),len(live),live,flush=True)
assert not live
print('PASS all 3/4-small pure noncoplanar 8-target proper grid cases, regardless of K6 node count')
