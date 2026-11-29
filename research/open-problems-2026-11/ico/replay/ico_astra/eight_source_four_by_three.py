"""Lift every possible 3/4-context native triangle prototype by another physical source slot, maintaining honest oriented exterior chord pencils. For a given possible fourth slot, its destinations in all the contexts are fixed once its directed pencil against slot zero is fixed. No miracle assumptions about the unknown source scales."""
from eight_triple_context_capacity import *
from itertools import product,permutations
def solve(t):
 _,_,W,Z=run();V,F=build();s=dot(V[0],V[0]);ch=list(combinations(range(30),2));A=defaultdict(set)
 for l in Path('/tmp/ico_chords30.dat').read_text().splitlines()[1:]:
  i,j,p=map(int,l.split())
  if p in Z:A[p].update((i,j))
 P={};G=[list(map(int,l.split()[2:]))for l in(h/'eight_physical_mirrors.dat').read_text().splitlines()[1:]];M={tuple(range(30))};Q=list(M)
 while Q:
  m=Q.pop()
  for r in G:
   z=tuple(r[i]for i in m)
   if z not in M:M.add(z);Q.append(z)
 for p,E in A.items():
  if len(E)<t:continue
  w=Z[p];sig=[sign(sub(dot(v,w[:3]),s))if w[3]!=O else -sign(dot(v,w[:3]))for v in V]
  for ep in(1,-1):P[p,ep]={i:j for e in E for i,j in((ch[e][0],ch[e][1]),(ch[e][1],ch[e][0]))if sig[i]==ep}
 def equiv(rows):
  return {tuple(sorted(tuple(p[w[j]]for j in u)for w in rows))for p in M for u in permutations(range(len(rows[0])))}
 R={tuple(sorted(z))for q,rows in W.items()if len(rows)>=t for z in combinations(rows,t)};base=[]
 while R:
  a=min(R);Z0=equiv(a);assert Z0<=R;R-=Z0;base.append(a)
 print('number of selected t-context triple source prototypes under true group and anonymous slot labels',t,len(base),flush=True)
 ncol=3
 while base and ncol<7:
  rem=[]
  for W0 in base:
   cols=list(zip(*W0));used={y for x in cols for y in x}
   sets=[{tuple(mp[x]for x in c)for mp in P.values()if all(x in mp for x in c)}for c in cols]
   E=set.intersection(*sets)
   for c in E:
    if set(c)&used:continue
    rem.append(tuple(sorted(tuple(w)+(z,)for w,z in zip(W0,c))))
  fresh=set(rem);canon=[];known=set()
  for z in sorted(fresh):
   if z in known:continue
   zz=equiv(z);known|=zz;canon.append(min(zz))
  ncol+=1
  print('t contexts',t,'source slots',ncol,'distinct lifted prototypes',len(canon),'full labelled native multiset count',len(known),'sample',canon[:1],flush=True)
  base=canon
if __name__=='__main__':solve(3);solve(4)
