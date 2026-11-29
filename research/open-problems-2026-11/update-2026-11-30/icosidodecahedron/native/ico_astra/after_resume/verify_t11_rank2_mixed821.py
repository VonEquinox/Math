"""Independent exact 8+2+1 closure, coflow via full support of augmented
color circuits; raw support after reconstructing facets, not before."""
from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
from itertools import combinations,permutations,product
from collections import Counter,defaultdict
import json
S=list(zip(*data0()[0]));N=ref(S[::-1])[0];V=[tuple(x[j]for j in reversed(N))for x in S]
def dot(a,b):return sumq(mul(x,y)for x,y in zip(a,b))
def bits(x):return [j for j in range(x.bit_length())if x>>j&1]
def im(f,p):return sum(1<<p[j]for j in bits(f))
E=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];J0=[sum(1<<i for i in a)for a in E]
def is_pure(F):
 for o in F:
  a,b=E[o];s={a}
  for _ in range(6):
   for e in F:
    if e!=o and s.intersection(E[e]):s.update(E[e])
  if b not in s:return False
 return True
# Independent previous height weak-orders + direct permutation test.
p0=(P/'verify_t11_grid_8_pure_plane.py').read_text()
exec(p0[p0.index('def qfac'):p0.index('C=Counter();T=')])
T={m:charts(m,6-m)for m in (2,3)}
exec(p0[p0.index('def order'):p0.index('# No H3')])
C=Counter();Q=[(q,F)for q,k,*F in(map(int,l.split())for l in(P/'verify_t11_grid_8_physical.dat').open())]
R=[sum(1<<i for i,u in enumerate(v)if u!=O)for v in S]
G=tuple(tuple(g)for g,z in Gp);D=[]
DS={}
for a,b,c in combinations(range(30),3):
 x,y,z=[J0[i]for i in(a,b,c)]
 if len({x,y,z})==3 and (x|y|z).bit_count()==3:DS[1<<a|1<<b|1<<c]=(a,b,c)
assert len(DS)==160
@lru_cache(None)
def domain(h,F):
 I=set(bits(h));p=-1
 while p!=len(I):
  p=len(I);rm=set()
  for j,b in enumerate(A):
   if F>>j&1:continue
   x=[r for r in I if b[r]]
   if x and max(b[r]for r in x)==min(b[r]for r in x):rm.update(x)
  I-=rm
 if not all(any(A[j][r]for r in I)for j in bits(F)):return 0
 return sum(1<<r for r in I)
@lru_cache(None)
def strict(h,F):
 if not h:return False
 I=bits(h);q=[[(r[i],0)for i in I]for j,r in enumerate(A)if not F>>j&1]
 k=len(ref(q)[0])
 return all(len(ref([*q,[(A[j][i],0)for i in I]])[0])>k for j in bits(F))
@lru_cache(None)
def facet(q,b):
 X=[V[i]for i in bits(b)];J=bits(q);n=ker(X)[0]
 L=[dot(V[i],n)for i in J];d=next(x for x in L if x!=O)
 h=tuple(div(x,d)for x in L);assert all(sign(x)>=0 for x in h)
 return h
@lru_cache(None)
def section(q,Fs,v,r):
 J=bits(q);W=[S[j][r]for j in J]
 if not any(x!=O for x in W):return True
 F=[facet(q,Fs[i])for i in bits(v)]
 for k in range(min(4,len(F)),0,-1):
  for L in combinations(F,k):
   p,Q0=ref([(*a,b)for a,b in zip(zip(*L),W)])
   if p==list(range(k))and all(sign(x[-1])>=0 for x in Q0[:k]):return True
 return False
def raw(L,F):
 h=(1<<32)-1
 for j in L:h&=R[j]
 return domain(h,F)
def smallGood(q,F,c):
 j,k=[i for i in bits(F)if i!=c];B=F^(1<<c)
 U=q|(1<<c);Z=q|B
 if domain(R[c],Z)!=R[c] or not strict(R[c],Z):return False
 if domain(R[j],U)!=R[j]or domain(R[k],U)!=R[k]:return False
 return strict(R[j],U)and strict(R[k],U)and strict(domain(R[j]&R[k],U),U)
live=[]
for q,F0 in Q:
 if min(im(q,g)for g in G)!=q:continue
 G0=[g for g in G if im(q,g)==q];J=bits(q);N0=len(F0)
 if not F0:J=order(J)
 for f,Js in DS.items():
  if q&f or min(im(f,g)for g in G0)!=f:continue
  C['pairs',N0]+=1
  Jc=[c for c in Js if is_pure(bits(q|(1<<c)))]
  if not Jc:continue
  C['coflow',N0]+=1
  if F0:
   F=tuple(sorted(F0));U=[raw(bits(q^a),f)for a in F]
   if not all(U):continue
   C['domain',N0]+=1
   if not all(section(q,F,sum(1<<i for i,h in enumerate(U)if h>>r&1),r)for r in reversed(range(32))):continue
   C['facet normalized cone',N0]+=1
   if not all(strict(h,f)for h in U):continue
   C['big with strict',N0]+=1
   K=[c for c in Jc if smallGood(q,f,c)]
   C['joint']+=len(K)
   if K:live.append((q,f,K))
  else:
   W={}
   for m,TT in T.items():
    for d in TT:
     B=[]
     for a in d:
      if a not in W:W[a]=raw([J[i]for i in bits(a)],f)
      B.append(W[a])
     if not all(B):continue
     if any(any(R[j]>>r&1 and not any(D>>i&u>>r&1 for D,u in zip(d,B))for r in range(32))for i,j in enumerate(J)):continue
     C['raw actual used',m]+=1
     if not all(strict(b,f)for b in B):continue
     C['big strict',m]+=1
     K=[c for c in Jc if smallGood(q,f,c)]
     if K:live.append((q,f,K,m,d))
print('independent pure-augmented mixed 8+2+1 shapes proper physical grid',dict(C),'live',len(live),live[:4],flush=True)
assert not live
print('PASS independent orthogonal three-axis all proper eight layouts; (8,2,1) and (9,2,1)')
