"""Independent exact 8-on-a-plane proper product slice closure for other pure size3.
Build physical octagons from triple cofactor planes, and use 40320 direct
boundary permutations of each of the independently derived 2 slice graphs."""
from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
from itertools import combinations,permutations,product
from collections import Counter,defaultdict
import json
S=list(zip(*data0()[0]));N=ref(list(reversed(S)))[0];V=[tuple(x[j]for j in reversed(N))for x in S];O1=(Q(1),Q(0))
def dot(a,b):return sumq(mul(x,y)for x,y in zip(a,b))
def norm(v):
 d=next(x for x in v if x!=O);return tuple(div(x,d)for x in v)
def bits(x):return [j for j in range(x.bit_length())if x>>j&1]
def im(f,p):return sum(1<<p[j]for j in bits(f))
E=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
def is_pure(F):
 for j,o in enumerate(F):
  a,b=E[o];s={a}
  for _ in range(6):
   for e in F:
    if e!=o and s.intersection(E[e]):s.update(E[e])
  if b not in s:return False
 return True
pure3=[sum(1<<i for i in J)for J in combinations(range(30),3)if is_pure(J)];assert len(pure3)==160
planes={norm(ker([V[j]for j in parts])[0])for parts in combinations(range(30),3)}
OCT=set()
for v in planes:
 J=[j for j,q in enumerate(V)if dot(v,q)==O]
 if len(J)>=8:
  OCT.update(tuple(l)for l in combinations(J,8)if is_pure(l))
assert len(OCT)==30
def qfac(H0,m,n):
 Q=[(1<<(i//n))|(1<<(m+i%n))for i in range(m*n)]
 if not 1 in H0 or not -1 in H0:return
 X=[Q[i]for i,v in enumerate(H0)if not v]
 for i in range(m*n):
  for j in range(i):
   if H0[i]==-H0[j]!=0 and (i//n==j//n or i%n==j%n):X.append(Q[i]|Q[j])
 if len(X)!=8:return
 return tuple(sorted(sum(1<<j for j,z in enumerate(X)if not z>>a&1)for a in range(6)))
def ctype(F):
 mark=defaultdict(list)
 for f in F:mark[f.bit_count()].append(f)
 def tup(H):
  return tuple(sorted(sum(1<<j for j,f in enumerate(H)if f>>i&1)for i in range(8)))
 return min(tup(sum(q,()))for q in product(*(permutations(mark[k])for k in sorted(mark))))
def charts(m,n):
 Z={}
 # Every weak order of labelled endpoints is obtained from a total order
 # by choosing which adjacent gaps are strict. This generator is disjoint
 # from the principal code's independent sorted banks.
 Hs=set()
 for p in permutations(range(6)):
  for t in range(32):
   a=[0]*6;s=0
   for j,i in enumerate(p):
    a[i]=s;s+=t>>j&1
   Hs.add(tuple((a[i]>a[j])-(a[i]<a[j])for i in range(m)for j in range(m,6)))
 for h in Hs:
  F=qfac(h,m,n)
  if F:Z.setdefault(ctype(F),F)
 assert len(Z)==2
 T=set()
 for F in Z.values():
  adj=[0]*8
  for i,j in combinations(range(8),2):
   G=255
   for f in F:
    if f>>i&f>>j&1:G&=f
   if G==(1<<i|1<<j):adj[i]|=1<<j;adj[j]|=1<<i
  for p in permutations(range(8)):
   if all(adj[i]>>j&1 for i,j in zip(p,p[1:]+p[:1])):
    T.add(tuple(sorted(255^sum(1<<j for j,i in enumerate(p)if f>>i&1)for f in F)))
 assert len(T)==14
 return T
C=Counter();T={m:charts(m,6-m)for m in (2,3)}
R=[sum(1<<i for i,v in enumerate(c)if v!=O)for c in S]
def order(J):
 b=ref([V[j]for j in J])[0];assert len(b)==3
 W=[tuple(V[j][i]for i in b)for j in J];A=[set()for j in J]
 for j in range(8):
  for k in range(j):
   Z=ker([W[j],W[k]])[0]
   if len({sign(dot(z,Z))for z in W})==2:A[j].add(k);A[k].add(j)
 assert set(map(len,A))=={2}
 T=[7,max(A[7])]
 while len(T)<8:T.append(next(iter(A[T[-1]]-{T[-2]})))
 return [J[j]for j in T]
# No H3 compensation in comparisons: check every physical pair.
near={};gr=Counter();live=[]
for J in sorted(OCT,reverse=True):
 q=sum(1<<j for j in J);hull=order(J);D0={}
 for m,Z in T.items():
  for F in Z:
   for x in F:
    if x in D0:continue
    h=(1<<32)-1
    for j in bits(x):h&=R[hull[j]]
    D0[x]=h
 for f in pure3:
  if f&q:continue
  B=[[(i,x)for i,x in enumerate(a)if x]for j,a in enumerate(A)if not f>>j&1]
  B1=[sum(1<<i for i,x in enumerate(A[j])if x)for j in bits(f)]
  seen={}
  def tr(x):
   v=D0[x];d=set(bits(v));c0=-1
   while len(d)!=c0:
    c0=len(d);rm=set()
    for row in B:
     e=[(i,a)for i,a in row if i in d]
     if e and max(a for i,a in e)==min(a for i,a in e):rm.update(i for i,a in e)
    d-=rm
   v=sum(1<<i for i in d)
   return v if all(v&b for b in B1)else 0
  C['fully physical octagon/triad']+=1
  for m,Z in T.items():
   for F in Z:
    C[m,'carrier']+=1
    U=[]
    for x in F:
     if x not in seen:seen[x]=tr(x)
     U.append(seen[x])
    if not all(U):continue
    for j,z in enumerate(hull):
     r=R[z]
     for d,h in zip(F,U):
      if d>>j&1:r&=~h
     if r:break
    else:live.append((J,f,m,F))
print('pure, coplanar, proper, 8 plus 3 literal replay',dict(C),'live',len(live),flush=True)
assert not live
print('PASS exhaustive proper octagon plus pure triad, no physical symmetry reduction')
