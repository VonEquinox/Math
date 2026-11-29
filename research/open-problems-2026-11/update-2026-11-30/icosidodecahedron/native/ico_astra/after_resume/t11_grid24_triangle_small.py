"""All possible small source(s), actual native receiver sets, full K6 node
imbalances: exact necessary tests for (8,3) and (8,2,1)."""
from t10_rank3_m7_raw import *
from collections import Counter,defaultdict
from itertools import combinations
import json
E=K6
S,_=data0();mask=tuple(sum(1<<i for i,z in enumerate(x)if z!=O)for x in zip(*S))
def inds(q):return [i for i in range(30)if q>>i&1]
@lru_cache(None)
def active(R,F):
 D=ALL^F;r=rk(R,D)
 return all(rk(R,D|(1<<j))>r for j in inds(F))
@lru_cache(None)
def cut(F,s):
 a,b=E[s]
 def reach(F,u):
  L={u};c=0
  while len(L)!=c:
   c=len(L)
   for j in inds(F):
    p,q=E[j]
    if p in L or q in L:L|={p,q}
  return L
 if b not in reach(F,a):return False
 for j in inds(F):
  u,v=E[j];U=reach(F^(1<<j),u)
  if v not in U and ((a in U)==(b in U)):return False
 return True
Q=defaultdict(set);T=Counter();J=set()
for L in (P/'t11_grid24_triangle_candidates.dat').read_text().splitlines():
 d,f,b,s,*g=map(int,L.split())
 Q[d,f,int(b)].add(tuple(g));T[d,'layouts']+=1
print('raw heavy axis layer',len(Q),dict(T),flush=True)
S0=[];S1=[]
for (d,f,br),g in sorted(Q.items()):
 a,b,c=inds(d)
 T[d,'different receivers']+=1
 if not br:
  T[d,'pure possible sets']+=1
  if active(mask[a]&mask[b]&mask[c],f):
   T[d,'pure necessary small source nonzero']+=1
   S0.append((d,f,len(g)))
 for k in (a,b,c):
  i,j=[l for l in (a,b,c)if l!=k]
  if not cut(f,k):continue
  T[d,'three classes nonzero co-cut possible']+=1
  if not active(mask[i]&mask[j],f|(1<<k)):continue
  if not active(mask[k],f|(1<<i)|(1<<j)):continue
  T[d,'three classes necessary smaller source nonzero']+=1
  S1.append((d,f,k,len(g)))
print('actual small-axis primitive rank and K6 terminal partial cover',dict(T),flush=True)
print('actual candidates (8,3)',len(S0),'(8,2,1)',len(S1),flush=True)
(P/'t11_grid24_triangle_small_candidates.json').write_text(json.dumps([S0,S1],separators=(',',':'))+'\n')
