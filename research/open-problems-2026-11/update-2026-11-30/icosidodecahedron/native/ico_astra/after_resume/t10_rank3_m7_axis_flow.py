"""Necessary all-layout audit for width20/22, t=10,s=3, M=7.
Only known true graph endpoints and mandatory row lines; remains a relaxation.
"""
import json
from pathlib import Path
from collections import Counter
from itertools import combinations
from functools import lru_cache
from math import gcd
P=Path(__file__).resolve().parent
from real_rays import H
A=tuple(map(tuple,json.loads((H/'ten_nine/k6Native.json').read_text())['edge']))
G=json.loads((P/'rank5_all_real_graphs.json').read_text())
@lru_cache(None)
def part(n):
 if not n:return ((),)
 return tuple(
  q for p in part(n-1) for q in ((*p,(n-1,)),*(tuple((g+(n-1,) if j==k else g)for j,g in enumerate(p))for k in range(len(p)))))
def edges(J):return tuple(A[j]for j in J)
@lru_cache(None)
def cparts(J):
 groups=[{i}for i in range(6)]
 for a,b in edges(J):
  n=next(i for i,g in enumerate(groups)if a in g);m=next(i for i,g in enumerate(groups)if b in g)
  if n!=m:
   groups[n]|=groups[m];groups.pop(m)
 return tuple(sorted(sum(1<<i for i in g)for g in groups))
@lru_cache(None)
def bridgecuts(J):
 g0=len(cparts(J));return tuple(next(g for g in cparts(tuple(k for k in J if k!=j))if g>>A[j][0]&1)for j in J
  if len(cparts(tuple(k for k in J if k!=j)))>g0)
@lru_cache(None)
def basis(ms):
 L=[]
 for m in ms:
  a=[(m>>i)&1 for i in range(6)]
  for i,b in L:
   if a[i]:
    q=b[i];r=a[i];a=[q*x-r*y for x,y in zip(a,b)];d=gcd(*a)
    if d:a=[x//d for x in a]
  if any(a):
   i=next(i for i,v in enumerate(a)if v)
   if a[i]<0:a=[-x for x in a]
   L.append((i,a))
 return L
def inspan(m,L):
 a=[(m>>i)&1 for i in range(6)]
 for i,b in L:
  if a[i]:
   q=b[i];r=a[i];a=[q*x-r*y for x,y in zip(a,b)];d=gcd(*a)
   if d:a=[x//d for x in a]
 return not any(a)
@lru_cache(None)
def flow(groups):
 m=len(groups);r=m-3
 if r<0:return 'rank lines'
 sg=tuple(sorted(g[0]for g in groups if len(g)==1));q=6-len(cparts(sg))
 if q>r:return 'singleton rank'
 if r-q>1:return 'stay'
 H0=cparts(sg)
 B={g:bridgecuts(g)for g in groups}
 def admissible(g,extra):
  if not B[g]:return True
  L=basis(tuple(sorted(set(cparts(g))|set(extra))))
  return not any(inspan(c,L)for c in B[g])
 outside=[g for g in groups if not admissible(g,H0)]
 if not outside:return 'stay'
 if r==q:return 'fixed singleton span'
 K=tuple(sorted({c for g in outside for c in cparts(tuple(sorted(set(g)|set(sg))))}))
 if any(not admissible(g,K)for g in outside):return 'common quotient line'
 return 'stay'
def merge(groups):
 J=[]
 for g in groups:
  g=set(g)
  while True:
   old=next((h for h in J if g&h),None)
   if old is None:break
   J.remove(old);g|=old
  J.append(g)
 return tuple(sorted(tuple(sorted(g))for g in J if g))
def mincost(k,aa):
 if len(aa)>2 or sum(aa)>5:return 100
 # minimal additional (pure, not pre-pinned) slots necessary to allow k actual triples
 if not aa:return [0,3,4,5,5,5][k] if k<=5 else 100
 if len(aa)==2:return 1 if sum(aa)==4 and k==1 else 100
 if aa[0]==3:return 2 if k<=2 else 100
 if aa[0]==2:return [0,2,3,3][k] if k<=3 else 100
 assert False,aa
def aud(E,X,Y,b,J):
 K=tuple(x for x in X if x!=b and x not in J)
 ekt={i:tuple(K.index(v)for v in E[i]if v in K)for i in Y}
 ejt={i:tuple(J.index(v)for v in E[i]if v in J)for i in Y}
 base=merge([{i}for i in Y]+[{i for i in Y if j in ekt[i]}for j in range(len(K))])
 if flow(base)!='stay':return 'base '+flow(base),0,()
 Kparts=[p for p in part(len(K)) if all(any(set(e)<=set(g)for g in p)for e in ekt.values()if len(e)==2)]
 T=Counter();out=[]
 for a in part(len(J)):
  if any(len(g)>2 for g in a)or sum(len(g)>1 for g in a)>1:continue
  # Occupancy is exact for each marked mixed axis: every opposite slot pair is marked.
  occ=[len(g)+1 for g in a]
  AX={j:k for k,g in enumerate(a)for j in g}
  JJ={i:frozenset(AX[j]for j in ejt[i])for i in Y}
  pairPlane={}
  for i in Y:
   if len(JJ[i])==2:pairPlane.setdefault(JJ[i],set()).add(i)
  for p in Kparts:
   ps=[{i for i in Y if set(g)&set(ekt[i])}for g in p]
   aa=[frozenset().union(*(JJ[i]for i in u))for u in ps]
   costs=[mincost(len(g),[occ[v]for v in h])for g,h in zip(p,aa)]
   if any(c+sum(occ[v]for v in h)>5 for c,h in zip(costs,aa)):
    T['plane capacity']+=1;continue
   if any(len(u&v)>1 for u,v in combinations(aa,2)):
    T['plane incidence rank']+=1;continue
   # Distinct short planes sharing a marked axis use disjoint sets of all other slots.
   if any(sum(c+sum(occ[v]for v in h if v!=k)for c,h in zip(costs,aa)if k in h)>10-q for k,q in enumerate(occ)):
    T['plane star capacity']+=1;continue
   for h,u in zip(aa,ps):
    if h in pairPlane:u.update(pairPlane[h])
   gr=merge([{i}for i in Y]+ps+list(pairPlane.values()))
   case=flow(gr);T[case]+=1
   if case=='stay':out.append((a,p,gr,tuple(tuple(sorted(h))for h in aa)))
 return 'refined',T,out
if __name__=='__main__':
 T=Counter();out=[];F=Counter()
 for E0,meta in G:
  w=meta[0][-1]
  if w not in (20,22):continue
  E=tuple(map(tuple,E0));d=Counter(v for e in E for v in e);V=tuple(v for v,n in d.items()if n>=2)
  r=[max((sum(set(e)<=set(x)for e in E)for x in combinations(V,i)),default=-100)for i in range(9)]
  assert r[8]==11 and max(r[i]+8-i for i in range(8))<=10
  for X in combinations(V,8):
   Y=tuple(i for i,e in enumerate(E)if set(e)<=set(X))
   if len(Y)!=11:continue
   for b in X:
    for l in (3,4):
     for J in combinations([v for v in X if v!=b],l):
      c,t,L=aud(E,X,Y,b,J);T[w,l,c]+=1
      if t:
       for k,n in t.items():F[w,l,k]+=n
      if L:out.extend((w,E,X,Y,b,J,z)for z in L)
 print('actual base markers',dict(T),flush=True)
 print('refined layouts',dict(F),flush=True)
 print('survivors by group size',dict(Counter((w,len(J),tuple(sorted(map(len,z[2]))))for w,E,X,Y,b,J,z in out)),flush=True)
 (P/'t10_rank3_m7_refined.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
