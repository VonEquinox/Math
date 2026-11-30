#!/usr/bin/env python3
from pathlib import Path
from itertools import combinations
from fractions import Fraction
import json,sys
from collections import Counter
from construct_ico import build, sub, neg, mul, add, O, U, dot, cross, diff, sign
from reflection_search import G
V,F=build();DL=list(F);N0=len(V)
assert N0==30 and len(F)==32
S=(json.loads(Path(sys.argv[1]).read_text())['S'])
assert S==[[list(v)for v in f[2]]for f in F.values()]
D=tuple(combinations(range(N0),2))
E=[diff(V[b],V[a])for a,b in D]
Z={}
seen=Counter()
def div(a,b):
 assert b!=O
 x,y=b;d=x*x+x*y-y*y
 z=mul(a,(x+y,-y))
 return tuple(Fraction(entry,d)for entry in z)
def mm(p,t,q):
 return tuple(add(x,mul(t,y))for x,y in zip(p,q))
world=tuple(v+(U,)for v in V)
for p,(a,b) in enumerate(D):
 for q in range(p):
  c,d=D[q]
  if len({a,b,c,d})<4:continue
  e,f=E[p],E[q];w=cross(e,f);P=diff(V[c],V[a])
  if dot(w,P)!=O:continue
  if w==(O,)*3:
   g=(*e,O);seen['infinity']+=1
  else:
   k=next(i for i in range(3)if w[i]!=O)
   t=div(cross(P,f)[k],w[k]);s=div(cross(P,e)[k],w[k])
   v=mm(V[a],t,e);assert v==mm(V[c],s,f)
   inside=sign(t)>=0 and sign(sub(U,t))>=0
   assert inside==(sign(s)>=0 and sign(sub(U,s))>=0)
   if inside:continue
   g=(*v,U);seen['finite']+=1
  key=tuple(div(x,next(v for v in g if v!=O))for x in g)
  Z.setdefault(key,set()).update((p,q))
C=[]
NS=[sum(1<<f for f,row in enumerate(S)if row[i]==[0,0])for i in range(N0)]
for X,inds in sorted(Z.items()):
 if len(inds)<3:continue
 assert len(set(i for k in inds for i in D[k]))==2*len(inds)
 key=','.join(str(v)for a in X for v in a)
 for sig in (1,-1):
  X0=tuple(neg(x)for x in X)if sig==-1 else X;w=[-1]*N0
  for k in inds:
   a,b=D[k];u,v=world[a],world[b]
   i,j,d=next((i,j,sub(mul(u[i],v[j]),mul(u[j],v[i])))for i,j in combinations(range(4),2)if mul(u[i],v[j])!=mul(u[j],v[i]))
   p=div(sub(mul(X0[i],v[j]),mul(X0[j],v[i])),d)
   q=div(sub(mul(u[i],X0[j]),mul(u[j],X0[i])),d)
   assert sign(p)*sign(q)==-1 and X0==tuple(add(mul(p,x),mul(q,y))for x,y in zip(u,v))
   if sign(p)<0:a,b=b,a
   assert w[a]==-1;w[a]=b
  ss=[sign(sub(mul(h,X0[3]),dot(n,X0[:3])))for n,h,r in F.values()]
  plus=sum(1<<i for i,t in enumerate(ss)if t>0);minus=sum(1<<i for i,t in enumerate(ss)if t<0)
  bank=[sum(1<<i for i,m in enumerate(NS)if not m&v)for v in [plus,minus]]
  assert all((bank[0]>>i&1)and (bank[1]>>w[i]&1)for i in range(30)if w[i]>=0)
  C.append(dict(C=key,sig=sig,w=w,n=len(inds),s=ss,F=bank))
def tok(X,g=tuple(range(30))):
 return tuple(sorted((g[i],g[j])for i,j in enumerate(X['w'])if j>=0))
Z0={tok(X):i for i,X in enumerate(C)};assert len(Z0)==len(C)
O0=[]
for X in C:O0.append(sorted({Z0[tok(X,g[32:])]for g in G}))
assert len(C)==514 and len(G)==120
res={ 'counts':dict(Counter(x['n']for x in C)), 'center':C,'H3':O0}
Path(sys.argv[2]).write_text(json.dumps(res,separators=(',',':')))
print('PASS exact prismatic common strict centres',len(Z),len(C),res['counts'],dict(seen),flush=True)
