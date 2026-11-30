"""Exact m2 residual circuit atlas, LARGE concurrent, small independent."""
from itertools import combinations,product
from pathlib import Path
from math import gcd
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
import json
P=Path(__file__).resolve().parent
cs={'__file__':str(P/'concurrent_m2_transverse_profiles.py')}
exec((P/'concurrent_m2_transverse_profiles.py').read_text().split('\n# Same-oriented common pair:',1)[0],cs)
circ=cs['circ'];dot=cs['dot'];cross=cs['cross'];det=cs['det'];c2=cs['c2'];scal=cs['scal'];shore=cs['shore'];cap=cs['cap']
K={}
def basis(d):return tuple(tuple(int(j==i)for j in range(d))for i in range(d))
def canon(a):
 f=gcd(*a)
 if not f:return a
 return tuple(i//(f if next(j for j in a if j)>0 else -f)for i in a)
@lru_cache(None)
def height_samples(N):
 d=len(N[0]);L=set()
 for J in combinations(N,d-1):
  if d==3:z=cross(*J)
  else:z=tuple((-1)**i*det(*(s[:i]+s[i+1:]for s in J))for i in range(4))
  if not any(z):continue
  z=canon(z);L.add(z);L.add(tuple(-x for x in z))
 R=[]
 for x in sorted(L):
  p=n=0
  for i,z in enumerate(N):
   a=dot(z,x)
   if a>0:p|=1<<i
   if a<0:n|=1<<i
  R.append((x,p,n))
 C={}
 def dfs(q,x,p,n,d0):
  if d0 and all(x):C.setdefault((p,n),x)
  if d0==d:return
  for k in range(q,len(R)):
   y,a,b=R[k]
   if p&b or n&a:continue
   dfs(k+1,tuple(i+j for i,j in zip(x,y)),p|a,n|b,d0+1)
 dfs(0,(0,)*d,0,0,0)
 return tuple(C.values())
FS=Counter()
EPS=(F(-2),F(-1),F(-1,2),F(1,4),F(1,2),F(3,4),F(3,2),F(2),F(3))
R0=((1,0),(0,1),(-1,-1))
for nm,tg in ((3,'same-332'),(2,'same-322'),(3,'mixed-332')):
 ext=int(nm==2);mix=tg.startswith('mixed')
 n=(3,nm,2,ext)
 typ=(0,0,0,*((1,)*nm),2,2,*((3,)*ext))
 for V0 in product(*(range(nj+1)for nj in n)):
  nt=sum(V0)
  if nt not in (4,5) or V0[0]>(1 if mix else 2):continue
  Q=[]
  for j,k in zip(n,V0):Q.extend([True]*k+[False]*(j-k))
  Z=[i for i,a in enumerate(Q)if a];NZ=[i for i,a in enumerate(Q)if not a];dd=len(NZ)
  M=(7,7,*( (0 if j==3 else 1<<j)|(8 if z else 0) for j,z in zip(typ,Q)))
  for t in (EPS if ext else (None,)):
   R=R0+(((t.denominator,t.numerator),)if ext else ())
   for s in product((-1,1),repeat=8):
    A=s[:3]; B=s[3:3+nm]; C=s[3+nm:5+nm]
    if len(set(A))==1 or len(set(B))==1 or len(set(C))==1:continue
    W=tuple(scal(g,R[j])for g,j in zip(s,typ))
    if sum(1 for _ in c2([W[i]for i in Z]))<2:continue
    D0=basis(dd)
    def place(y):
     g=dict(zip(NZ,y))
     return [(0,0,1),(0,0,-1 if mix else 1),*[(x,z,g.get(i,0))for i,(x,z)in enumerate(W)]]
    X0=place((0,)*dd);Xp=[place(p)for p in D0]
    conv=set(D0)
    for v in combinations(range(10),3):
     f=lambda a:det(*(a[k]for k in v))
     e=f(X0);g=tuple(f(y)-e for y in Xp)
     if e:assert not any(g)
     if any(g):conv.add(canon(g))
    Xrep=height_samples(tuple(sorted(conv)))
    FS[tg,'sign panels']+=len(Xrep);FS[tg,'configuration']+=1
    p0=[(i,j)for i,j in combinations(range(3),2)if s[i]!=s[j]]
    assert len(p0)==2
    for y in Xrep:
     g=dict(zip(NZ,y));r,q=[g.get(i,0)+g.get(j,0)for i,j in p0]
     if (r*q>=0 if mix else not(r<0 and q<0)):continue
     X=place(y)
     if not shore(X):continue
     C0=list(circ(X));N=len(C0);D=[]
     for Q0 in C0:
      m=15
      for j,k in enumerate(M):
       if Q0>>j&1:m&=k
      D.append(m)
     sh=tuple(sum(bool(m>>j&1)for m in D)for j in range(4))
     if min(sh[1:])<2 or sh[0]<4:continue
     assert sh[0]==4
     FS[tg,'local N',N]+=1
     if N<19:continue
     if any(sum(bool(m&c)for m in D)<4 for c in (6,10,12)):continue
     for c in range(1,16):
      a=1+sum(bool(m&c)for m in D);b=2*c.bit_count()+3*(c&1)
      if cap[min(N+1,31)][min(a,31)]<b:break
     else:
      FS[tg,'live N',N]+=1
      K[tg,M,tuple(C0),tuple(D)]=(N,M,C0,D,sh,tg)

print('m2 nontransverse exact source stats',len(K),flush=True)
for tg in ('same-332','same-322','mixed-332'):
 print(tg,[(key[1:],n)for key,n in sorted(FS.items())if key[0]==tg],flush=True)
print('post quotient short/circuit capacities',
      sorted(Counter((n,sh,tg)for n,m,c,d,sh,tg in K.values()).items()),flush=True)
(P/'nontransverse_m2_profiles.json').write_text(json.dumps(sorted(K.values()),separators=(',',':'))+'\n')
