"""Cyclic cores of the physical endpoint graph at sharp model size. If e>v, exact equality forces every true 2-core vertex; a proper omitted subset preserves cost iff each omitted connected component is a tree attached by a single edge. Thus all cyclic core endpoints are physically mandatory without guessing any of the merely allowed private targets."""
from original_balanced_real import data0
from polar_threelevel_pencils import O,sign,div,neg,sub,mul,add,sumq,keyq, Q
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from collections import Counter
from positive_orbits import G
import json,subprocess,sys,os
h=Path(__file__).resolve().parent
def canon(z):
 q=next(x for x in z if x!=O);return tuple(div(x,q)for x in z)
@lru_cache(None)
def run():
 S,G0=data0();out=[];dirs=[]
 for l in(h/'original_balanced_le22.dat').read_text().splitlines():
  w0,*u=l.split();beta=tuple(zip(*[iter(list(map(Q,u)))]*2));v=[[],[]];E=[]
  for j in range(30):
   g=[sumq(mul(a,b)for a,b in zip(beta,z))for z in zip(*G0[j])];x=[div(t,r[j])for t,r in zip(g,S)if r[j]!=O];mn,mx=min(x,key=keyq),max(x,key=keyq);p=canon(tuple(sub(t,mul(mn,r[j]))for t,r in zip(g,S)));q=canon(tuple(sub(mul(mx,r[j]),t)for t,r in zip(g,S)));ans=[]
   for side,vec in enumerate((p,q)):
    if vec not in v[side]:v[side].append(vec)
    ans.append(v[side].index(vec))
   E.append(tuple(ans))
  V=tuple(v[0]+v[1]);E=[(p,q+len(v[0]))for p,q in E];adj=[set()for z in V]
  for p,q in E:adj[p].add(q);adj[q].add(p)
  visited=set();core=set();co=[]
  for j in range(len(V)):
   if j in visited:continue
   a={j};Q0=[j]
   for i in Q0:
    nb=adj[i]-a;a|=nb;Q0.extend(nb)
   visited|=a;n=len(a);m=sum(len(adj[i])for i in a)//2;ct=0
   if m>n:
    d={i:len(adj[i]) for i in a};E0=[i for i in d if d[i]<2]
    for i in E0:
     for v0 in adj[i]:
      d[v0]-=1
      if d[v0]==1:E0.append(v0)
    c=a-set(E0);ct=len(c);core|=c
   co.append((n,m,ct))
  assert sum(min(n,m)for n,m,c in co)==int(w0);out.append((beta,int(w0),V,E,core));print('native',len(out)-1,'width',w0,'two shore',list(map(len,v)),'components (vertices,edges,forced cyclic 2-cores)',co,flush=True)
 # certify physical equivalence on all actual rays, not simply equality of support masks or assuming an outer is equivariant
 def transported(V,g):
  z=[]
  for v in V:
   u=[O]*32
   for j,q in enumerate(v):u[g[j]]=q
   z.append(canon(u))
  return frozenset(z)
 occ=set();R=[]
 for j,(beta,w,V,E,core)in enumerate(out):
  if j in occ:continue
  refs=[k for k,(_,w1,_,_,_)in enumerate(out)if w1==w];orbs={transported(V,g) for g in G};eq=[k for k in refs if frozenset(out[k][2])in orbs];assert not occ.intersection(eq);occ|=set(eq);R.append([j,len(eq),w]);C=[V[i] for i in sorted(core)];B=list(zip(*C))+[] if C else [];XX=[list(C[i][k]for i in range(len(C)))+list(S[k])for k in range(32)];(h/f'original_balanced_physical_core{w}_{j}.json').write_text(json.dumps(dict(B=[[[str(a),str(b)]for a,b in row]for row in XX],ids=eq,core=len(C),w=w))+'\n')
 print('PASS physical full ray equivalence orbits',R,flush=True);return out,R
if __name__=='__main__':run()
