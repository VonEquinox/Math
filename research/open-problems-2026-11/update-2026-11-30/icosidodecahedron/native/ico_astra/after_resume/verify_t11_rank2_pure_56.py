"""Independent 5+6 exact closure: concurrent projective chords instead of
base extensions, exact forced slot ranks and Fourier--Motzkin gauge instead
of direct-box vertex tests. Both implementations reconstruct physical data."""
from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
from itertools import combinations,product
from collections import Counter,defaultdict
from math import gcd
import json
S=list(zip(*data0()[0]));P0=ref(list(reversed(S)))[0];V=[tuple(v[i]for i in reversed(P0))for v in S];U=(Q(1),Q(0))
def dot(a,b):return sumq(mul(x,y)for x,y in zip(a,b)if x!=O and y!=O)
def Sum(a,b):return tuple(sumq((x,y))for x,y in zip(a,b))
def Diff(a,b):return tuple(sub(x,y)for x,y in zip(a,b))
def Scale(v,s):return tuple(mul(x,s)for x in v)
def eqn(v):
 d=next(x for x in v if x!=O);return Scale(v,div(U,d))
def bits(x):return [j for j in range(x.bit_length())if x>>j&1]
def mk(J):return sum(1<<j for j in J)
def im(x,f):return mk(f[i]for i in bits(x))
E=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
def pure(J):
 for a in J:
  s,t=E[a];R={s}
  for q in range(6):
   for j in J:
    if j!=a and R.intersection(E[j]):R.update(E[j])
  if t not in R:return False
 return True
planes={eqn(ker([V[j]for j in K])[0])for K in combinations(range(30),3)}
four={};five=set()
for p in planes:
 J=[i for i,v in enumerate(V)if dot(p,v)==O]
 if len(J)>=4:
  for K in combinations(J,4):four.setdefault(K,None)
 if len(J)>=5:
  five.update(mk(L)for L in combinations(J,5)if pure(L))
assert len(four)==2235 and len(five)==24
D=defaultdict(dict)
for J in sorted(four):
 b=ker(list(zip(*(V[j]for j in J))))[0];p=[i for i,x in enumerate(b)if sign(x)>0];n=[i for i,x in enumerate(b)if sign(x)<0];assert len(p)==len(n)==2
 for a,c in product(p,n):
  q=Diff(Scale(V[J[a]],b[a]),Scale(V[J[c]],neg(b[c])))
  d=next(x for x in q if x!=O)
  x,y=J[a],J[c];u,v=div(b[a],d),div(neg(b[c]),d)
  if sign(d)<0:x,y,u,v=y,x,neg(v),neg(u)
  G=eqn(q);p0=(x,y,u,v);T=D[G]
  if (x,y) in T:assert T[x,y]==p0
  else:T[x,y]=p0
G=defaultdict(dict);n=0
for k,R in D.items():
 for W in combinations(sorted(R.values()),3):
  J=sorted(j for x,y,u,v in W for j in (x,y))
  if len(set(J))!=6 or not pure(J):continue
  p=tuple(sorted((x,y)for x,y,u,v in W));q=tuple(sorted((y,x)for x,y,u,v in W));p=min(p,q)
  G[mk(J)].setdefault(p,W)
assert len(G)==2030 and sum(len(y)for y in G.values())==2090
d0=json.loads((P/'t11_grid_all_direct_six_pure.json').read_text())
assert {(mk(j),min(tuple(sorted(zip(*[r for r,u in w]))),tuple(sorted(zip(*[r for r,u in reversed(w)])))))for j,w in d0}=={(j,k)for j,R in G.items()for k in R}
print('PASS independent 2030 pure six sets, 2090 direct layouts and all 24 pure five sets',flush=True)
def reduce(W):
 return ref(W)[0]
def local(h,f):
 R=set(bits(h));Z=[j for j in range(30)if not f>>j&1]
 while True:
  Q=set()
  for j in Z:
   T=[i for i in R if A[j][i]]
   if T and len({A[j][i]for i in T})==1:Q.update(T)
  if not Q:break
  R-=Q
 R=sorted(R)
 if not all(any(A[j][r]for r in R)for j in bits(f)):return 0
 # Stronger exact primitive-rank gate is not required for equivalence;
 # use exact affine matching of active rows only later as desired.
 return mk(R)
Pj=[mk(i for i,z in enumerate(v)if z!=O)for v in S]
@lru_cache(None)
def pent(f):
 J=bits(f);p=ref([V[j]for j in J])[0];assert len(p)==3
 W=[tuple(V[j][i]for i in p)for j in J];F=[]
 for j,k in combinations(range(5),2):
  h=[dot(ker([W[j],W[k]])[0],v)for v in W]
  if min(sign(x)for x in h)<0 and max(sign(x)for x in h)>0:continue
  z=next(x for x in h if x!=O);h=tuple(div(x,z)for x in h)
  a=(1<<32)-1
  for i,u in zip(J,h):
   if u!=O:a&=Pj[i]
  F.append((a,h))
 assert len(F)==5
 return F
def min0(a,b):return a if sign(sub(a,b))<=0 else b
def fm(L,d):
 # homogeneous coordinates [coeff..., const] >= 0
 for k in range(d-1,-1,-1):
  Y=[[],[],[]]
  for r in L:Y[sign(r[k])+1].append(r)
  if Y[0] and Y[2]:
   for a,b in product(Y[0],Y[2]):
    z=Sum(Scale(a,b[k]),Scale(b,neg(a[k])));Y[1].append(z)
  L=[]
  for r in Y[1]:
   a=tuple(x for i,x in enumerate(r)if i!=k)
   if not any(x!=O for x in a[:-1]):
    if sign(a[-1])<0:return False
    continue
   z=next(x for x in a[:-1]if x!=O)
   L.append(Scale(a,div(U,z if sign(z)>0 else neg(z))))
  L=list(set(L))
 return all(sign(r[-1])>=0 for r in L)
@lru_cache(None)
def gauge(f,W):
 G=[[Scale(S[w[i]],w[i+2])for w in W]for i in (0,1)]
 Y=[tuple(map(min0,a,b))for a,b in zip(*G)]
 x=Diff(G[0][0],Y[0]);assert all(Diff(a,b)==x for a,b in zip(G[0],Y))
 assert all(Diff(a,b)==Diff(G[1][0],Y[0])for a,b in zip(G[1],Y))
 u=tuple(min0(a,min0(b,c))for a,b,c in zip(*Y));K=[i for i,t in enumerate(u)if t!=O]
 d=[dot(tuple((c,0)for c in a),x)for a in A]
 A0=[[ *((a[i],0)for i in K),d[j]]for j,a in enumerate(A)if not f>>j&1]
 p,L=ref(A0)
 if len(K) in p:return 'affine'
 free=[k for k in range(len(K))if k not in p];R=[];J=[]
 for k,i in enumerate(K):
  if k in p:
   v=L[p.index(k)];t=tuple(neg(v[l])for l in (*free,len(K)))
  else:t=tuple(U if k==l else O for l in (*free,len(K)))
  R.append(t);R.append(tuple(neg(z)for z in t[:-1])+(sub(u[i],t[-1]),))
 return 'live' if fm(R,len(free))else 'box'
L=[];C=Counter();Fp=tuple(tuple(g)for g,t in Gp)
for f in sorted(five,reverse=True):
 if min(im(f,g)for g in Fp)!=f:continue
 stab=[g for g in Fp if im(f,g)==f];J=bits(f);D=pent(f)
 for g in sorted(G,reverse=True):
  if g&f or min(im(g,p)for p in stab)!=g:continue
  C['pairs']+=1
  R=[local(h,g)for h,v in D]
  if not all(R):continue
  C['locally mandatory']+=1
  c=Counter(gauge(f,W)for W in G[g].values());C.update(c)
  if not c['live']:continue
  # Check the 5-side coordinate cone only AFTER exact box, reversing tests.
  for r in range(31,-1,-1):
   target=[S[j][r]for j in J]
   if all(v==O for v in target):continue
   allowed=[v for z,(h,v) in zip(R,D)if z>>r&1]
   okay=False
   for k in range(min(3,len(allowed)),0,-1):
    for H0 in combinations(allowed,k):
     y,T0=ref([(*a,b)for a,b in zip(zip(*H0),target)])
     if y==list(range(k))and all(sign(x[-1])>=0 for x in T0[:k]):okay=True;break
    if okay:break
   if not okay:
    C['fails physical row after gauge']+=1;break
  else:L.append((f,g))
print('independent direct six joint FM + necessary five facets',dict(C),'survivors',L,flush=True)
assert not L
print('PASS all (6,6) completions impossible, via independently enumerated layouts and exact positivity boxes')
