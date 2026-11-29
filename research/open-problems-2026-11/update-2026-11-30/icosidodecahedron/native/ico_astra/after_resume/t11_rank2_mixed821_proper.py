"""Unrestricted-left-rank necessary proper eight-grid under three actual
failure directions (8,2,1). Complete finite physical adjacency charts."""
from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
from itertools import combinations,combinations_with_replacement as cwr
from collections import Counter
from math import gcd
import json
S=list(zip(*data0()[0]));I=ref(S)[0];V=[tuple(v[i]for i in I)for v in S];ALL=(1<<32)-1
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];em=[sum(1<<k for k in q)for q in K]
Q=[(q,Fs)for q,k,*Fs in (map(int,l.split())for l in (P/'t11_grid_8_native_geometry_any_candidates.dat').open())]
C=Counter()
def bits(q):
 while q:
  x=q&-q;q-=x;yield x.bit_length()-1
def im(q,p):return sum(1<<p[j]for j in bits(q))
Gp=tuple(tuple(p)for p,c in Gp)
R=[sum(1<<k for k,u in enumerate(z)if u!=O)for z in S]
Pm=[sum(1<<k for k,v in enumerate(r)if v>0)for r in A]
Nm=[sum(1<<k for k,v in enumerate(r)if v<0)for r in A]
AM=tuple(a|b for a,b in zip(Pm,Nm))
def qtrim(h,f):
 z=h^1
 while z!=h:
  z=h
  for j in bits(((1<<30)-1)^f):
   if not h&Pm[j]:h&=~Nm[j]
   if not h&Nm[j]:h&=~Pm[j]
 return h
def elim(z,Y):
 for e,r in Y:
  if z[e]:
   z=[r[e]*x-z[e]*y for x,y in zip(z,r)]
   g=gcd(*z)
   if g>1:z=[x//g for x in z]
 return z
@lru_cache(None)
def trim(h,f):
 h=qtrim(h,f)
 if not all(h&AM[j]for j in bits(f)):return 0
 M=list(bits(h));Y=[]
 for j in bits(((1<<30)-1)^f):
  t=elim([A[j][i] for i in M],Y);k=next((i for i,x in enumerate(t)if x),None)
  if k is not None:Y.append((k,t))
 return h if all(any(elim([A[j][i] for i in M],Y))for j in bits(f))else 0
def dot(z,w):return sumq(mul(x,y)for x,y in zip(z,w))
def hull_order(J):
 p=ref([V[j]for j in J])[0];assert len(p)==3
 W=[tuple(V[j][i]for i in p)for j in J];G=[[]for j in J]
 for i,j in combinations(range(8),2):
  l=ker([W[i],W[j]]);assert len(l)==1
  q={sign(dot(w,l[0]))for w in W};assert len(q)==3 or q in ({0,-1},{0,1})
  if len(q)==2:G[i].append(j);G[j].append(i)
 assert set(map(len,G))=={2}
 L=[0,G[0][0]]
 while len(L)<8:
  j,=tuple(k for k in G[L[-1]]if k!=L[-2]);assert j not in L;L.append(j)
 assert L[-1]in G[0];return tuple(J[i]for i in L)
prefix=(P/'t11_grid_8_pure_plane.py').read_text().split('def gtypes')[1].split('Ta=')[0]
exec('def gtypes'+prefix)
Ta={m:tab(m,6-m)for m in (2,3)}
D=[]
for i,j,k in combinations(range(30),3):
 a,b,c=em[i],em[j],em[k]
 if (a|b|c).bit_count()!=3 or len({a,b,c})<3:continue
 f0=(1<<i)|(1<<j)|(1<<k)
 for e in (i,j,k):D.append((f0^(1<<e),e))
assert len(D)==480
def reach(q,u):
 n=1<<u
 while True:
  w=n
  for j in bits(q):
   if w&em[j]:n|=em[j]
  if w==n:return w
@lru_cache(None)
def cuts(q,s):
 a,b=K[s]
 if not reach(q,a)>>b&1:return False
 for e in bits(q):
  u,v=K[e];r=reach(q^(1<<e),u)
  if not(r>>v&1)and (r>>a&1)==(r>>b&1):return False
 return True
def fas(q,F,i):
 n=ker([V[k]for k in bits(i)])[0]
 W=[dot(n,V[k])for k in bits(q)]
 v=next(w for w in W if w!=O)
 T=[div(w,v)for w in W]
 assert all(sign(w)>=0 for w in T)
 return tuple(T)
def coeff_possible(J,f,slots,T,base):
 W0={};T=tuple(T)
 for r in range(32):
  allowed=[t for t,h in zip(T,slots)if h>>r&1]
  z=[S[j][r]for j in J]
  if all(x==O for x in z):continue
  poss=False
  for k in range(1,min(base,len(allowed))+1):
   for b in combinations(allowed,k):
    p,W=ref([(*x,y)for x,y in zip(zip(*b),z)])
    if p==list(range(k))and all(sign(v[-1])>=0 for v in W[:k]):
     poss=True;break
   if poss:break
  if not poss:return False
 return True
live=[]
for q,F in Q:
 if min(im(q,g)for g in Gp)!=q:continue
 Hh=list(bits(q));F0=F
 if not F:Hh=hull_order(Hh)
 stab=[g for g in Gp if im(q,g)==q]
 for b,c in D:
  f=b|(1<<c)
  if q&f or min((im(b,g),g[c])for g in stab)!=(b,c):continue
  k=len(F);C['pairs',k]+=1
  if not cuts(q,c):continue
  C['coflow',k]+=1
  if trim(R[c],q|b)!=R[c]:continue
  a1,a2=list(bits(b));d=q|(1<<c)
  if trim(R[a1],d)!=R[a1] or trim(R[a2],d)!=R[a2] or not trim(R[a1]&R[a2],d):continue
  C['actual medium+single geometry',k]+=1
  def raw(a):
   h=ALL
   for j in a:h&=R[j]
   return trim(h,f)
  if F:
   E=[raw(bits(q^p))for p in F]
   if not all(E):continue
   C['nonplanar raw',k]+=1
   if not coeff_possible(Hh,f,E,[fas(q,F,p)for p in F],4):continue
   live.append((q,b,c,0,F,E));C['passes',0]+=1
  else:
   buf={}
   for m,T in Ta.items():
    for D0 in T:
     U=[]
     for a in D0:
      if a not in buf:buf[a]=raw([Hh[i]for i in bits(a)])
      U.append(buf[a])
     C['coplanar physical assignments',m]+=1
     if not all(U):continue
     qs=[0]*8
     for a,u in zip(D0,U):
      for j in bits(a):qs[j]|=u
     if any(R[j]&~u for j,u in zip(Hh,qs)):continue
     C['passes',m]+=1
     live.append((q,b,c,m,D0,U))
print('three active failure axes (8,2,1), proper grid capacity and true raw support',dict(C),'live',len(live),flush=True)
(P/'t11_rank2_mixed821_proper_candidates.json').write_text(json.dumps(live,separators=(',',':'))+'\n')
