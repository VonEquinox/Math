"""Complete given the literal 30 points: every actual directly native
projective 3x3 grid is determined by a 2x2 base and two exact shifts.
Field sieve never discards bad modular denominators or zero shift residues."""
from real_rays import *
from original_eleven_cone_game import A
from collections import Counter,defaultdict
from itertools import combinations
from math import lcm
from fractions import Fraction as F
import json
S=list(zip(*data0()[0]));p=ref(S)[0];assert len(p)==4
V=[tuple(a[i]for i in p)for a in S]
I=(F(1),F(0));Z=O

def norm(v):
 q=next(a for a in v if a!=O);return tuple(div(a,q)for a in v)
def sub0(a,b):return tuple(sub(x,y)for x,y in zip(a,b))
def plus(a,b):return tuple(sumq((x,y))for x,y in zip(a,b))
def multi(a,b):return tuple(mul(x,b)for x in a)
W={norm(v):i for i,v in enumerate(V)};assert len(W)==30
P0=set()
for a in combinations(V,3):
 z=ker(list(a));assert len(z)==1; P0.add(norm(z[0]))
P4=set();P6=Counter()
for p0 in P0:
 Q0=tuple(i for i,q in enumerate(V)if sumq(mul(a,b)for a,b in zip(q,p0))==O)
 if len(Q0)>=4:
  P6[len(Q0)]+=1;P4.update(combinations(Q0,4))
print('exact native planes >=4',dict(P6),'quadruples',len(P4),flush=True)
# Pick a sufficiently large split prime and support-normalize each projection.
# For any bad reduced pair the exact path will be retained, never removed.
pm=1009;zz=next(d for d in range(pm)if (d*d-d-1)%pm==0)
def modvec(a):
 den=lcm(*(F(u).denominator for z in a for u in z))
 return [int(F(u)*den+F(v)*den*zz)%pm for u,v in a]
VM=list(map(modvec,V))
M={};S2={}
for i,j in combinations(range(30),2):
 a,b=V[i],V[j];x,y=VM[i],VM[j]
 def bx(a,b,u,v):return sub(mul(a[u],b[v]),mul(a[v],b[u]))
 Q=next(((u,v,bx(a,b,u,v))for u,v in combinations(range(4),2)if bx(a,b,u,v)!=O),None);assert Q
 S2[i,j]=Q
 px=next(((u,v)for u,v in combinations(range(4),2)if (x[u]*y[v]-x[v]*y[u])%pm),None)
 if px:
  u,v=px;c=(x[u]*y[v]-x[v]*y[u])%pm;F0=[]
  for w in range(4):
   if w in px:continue
   g=[0]*4;g[w]=c;g[u]=x[v]*y[w]-x[w]*y[v];g[v]=x[w]*y[u]-x[u]*y[w];F0.append(tuple(k%pm for k in g))
  M[i,j]=tuple(F0)
 else:M[i,j]=()
print('modular sieve split prime',pm,'bad projection pairs retained',sum(not h for h in M.values()),flush=True)
@lru_cache(None)
def pairs(g):
 q=modvec(g);L=[]
 for (i,j),m in M.items():
  if any(sum(a*b for a,b in zip(h,q))%pm for h in m): continue
  a,b=V[i],V[j];u,v,c=S2[i,j]
  x=div(sub(mul(g[u],b[v]),mul(g[v],b[u])),c);y=div(sub(mul(a[u],g[v]),mul(a[v],g[u])),c)
  if sign(x)*sign(y)!=-1 or plus(multi(a,x),multi(b,y))!=g:continue
  if sign(x)>0:L.append((j,i,multi(b,neg(y)),multi(a,x)))
  else:L.append((i,j,multi(a,neg(x)),multi(b,y)))
 return L
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
def bridge(J):
 out=[]
 for e in J:
  a,b=K[e];R={a};old=set()
  while R!=old:
   old=set(R)
   for j in J:
    if j!=e and set(K[j])&R:R.update(K[j])
  if b not in R:out.append(e)
 return out
L0=set();C=Counter();Saves=[]
for idx,F0 in enumerate(sorted(P4)):
 l=ker([[V[j][i]for j in F0]for i in range(4)]);assert len(l)==1; l=l[0];signs=list(map(sign,l));assert signs.count(1)==signs.count(-1)==2
 z=signs[0];d=next(i for i in range(1,4)if signs[i]==z);x,y=[i for i in range(1,4)if i!=d]
 F1=[F0[i]for i in (0,x,y,d)];g=[multi(V[F0[i]],div(l[i]if signs[i]==z else neg(l[i]),l[0]))for i in (0,x,y,d)];assert plus(g[0],g[3])==plus(g[1],g[2]);assert g[0]==V[F0[0]]
 r=sub0(g[2],g[0]);c=sub0(g[1],g[0]);
 for e,f,u,v in pairs(c):
  if e<=F0[0]or f<=F0[0]or e in F1 or f in F1:continue
  assert sub0(v,u)==c
  for a,b,w,x0 in pairs(r):
   if a<=F0[0]or b<=F0[0]or a in F1 or b in F1 or a in (e,f)or b in (e,f):continue
   assert sub0(x0,w)==r
   h=sub0(plus(u,w),g[0]);
   if not any(h):continue
   k=W.get(norm(h),-1);J=tuple(sorted((*F1,e,f,a,b,k)))
   if k<=F0[0] or len(set(J))!=9:continue
   tt=next(h0 for h0,(p0,q0) in enumerate(zip(h,V[k]))if q0!=O);lam=div(h[tt],V[k][tt]);
   if sign(lam)<=0:continue
   assert h==multi(V[k],lam)
   C['arrangement']+=1
   if J in L0:continue
   L0.add(J);b0=bridge(J);C[len(b0)]+=1
   Saves.append((J,b0,[(F1[0],F1[1],a),(F1[2],F1[3],b),(e,f,k)]))
 if idx%250==0:print('catalogued bases',idx+1,'receiver masks',len(L0),'pair-cache',pairs.cache_info(),flush=True)
print('COMPLETE directly native 3x3 positive-projective grids',len(P4),'base sets',len(L0),'9-set masks',dict(C),flush=True)
(P/'t11_grid33_all_projective_direct.json').write_text(json.dumps(Saves,separators=(',',':'))+'\n')
