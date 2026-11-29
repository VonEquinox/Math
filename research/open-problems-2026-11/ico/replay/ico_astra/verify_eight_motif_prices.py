"""Independent native joint-capacity replay. A selected connected component of an orbit grid is determined by the location of any ONE vertex: walk the actual physical reflection permutations across changed edges. Two chosen components cannot overlap (their distinct grid positions demand incompatible strict winners). This is a different exact algorithm than the original all-coordinate placement recursion."""
from pathlib import Path
from itertools import product,combinations
from collections import Counter,defaultdict
from math import prod
from functools import lru_cache
h=Path(__file__).resolve().parent
def go():
 ph=[list(map(int,l.split()[2:]))for l in(h/'eight_physical_mirrors.dat').read_text().splitlines()[1:] for s in(0,1)];R={};it=iter((h/'eight_mirror_root_cliques.dat').read_text().splitlines());ALL=(1<<30)-1
 for l in it:
  n,*v=map(int,l.split());gs=tuple(v[:n]);nc=v[-1];K=prod(k+1 for k in gs);edges=[(g,i,j)for g,k in enumerate(gs)for i,j in combinations(range(k),2)];e=len(edges)
  for ix in range(nc):
   q=list(map(int,next(it).split()));D={k:t for k,t in zip(edges,q[1:e+1])};W=tuple(tuple(s//prod(1+k for k in gs[:j])%(gs[j]+1)-1 for j in range(n))for s in q[1+e+K:]);R[gs,ix]=(D,W)
 P={};o0={}
 for l in(h/'eight_dense_root_cuts.dat').open():
  v=list(map(int,l.split()));i,k=v[:2];t=v[2:2+k];n=t[0];gs=tuple(t[1:n+1]);cc=t[n+2:];J=1<<n;K=prod(z+1 for z in gs);w=[prod(1+z for z in gs[:j])for j in range(n)];N=tuple(cc[sum(s for j,s in enumerate(w)if u>>j&1)+m*K]for m in(0,1)for u in range(J));old=tuple(x for x,p in enumerate(v[3+k:])if p==-1);P[i]=(gs,N);o0[i]=set(old)
 @lru_cache(None)
 def roots(gs,idx,b):
  d,W=R[gs,idx];coord=list(product(*(range(k)if b>>j&1 else[-1]for j,k in enumerate(gs))));M=len(coord);domain=[{j for j,z in enumerate(W)if all(x<0 or x==y for x,y in zip(q,z))}for q in coord];assert all(not(domain[i]&domain[j])for i,j in combinations(range(M),2));adj=[{}for q in coord]
  for i,j in combinations(range(M),2):
   a=coord[i];c=coord[j];delta=[r for r in range(len(a))if a[r]!=c[r]]
   if len(delta)==1:
    s=delta[0];u,v=sorted((a[s],c[s]));adj[i][j]=adj[j][i]=d[s,u,v]
  loc={};sets=[]
  for x in range(1<<M):
   G={i for i in range(M)if x>>i&1};com=[]
   while G:
    anchor=min(G);Q={anchor};todo=[anchor]
    while todo:
     i=todo.pop()
     for j in adj[i]:
      if j in G and j not in Q:Q.add(j);todo.append(j)
    G-=Q;key=tuple(sorted(Q));com.append(key)
    if key in loc:continue
    out=[]
    for u in domain[anchor]:
     ass={anchor:u};todo=[anchor];ok=True
     while todo and ok:
      i=todo.pop()
      for j,r in adj[i].items():
       if j not in Q:continue
       v=ph[r][ass[i]]
       if v not in domain[j]or j in ass and ass[j]!=v:ok=False;break
       if j not in ass:ass[j]=v;todo.append(j)
     if ok:assert len(ass)==len(Q);out.append(sum(1<<v for v in ass.values()))
    loc[key]=tuple(out)
   if all(loc[c]for c in com):sets.append(tuple(com))
  return loc,sets
 @lru_cache(None)
 def coeff(gs,idx,b,T,a,c):
  loc,sets=roots(gs,idx,b);best={q:max((a-c)*(u&T).bit_count()+c*len(q)for u in X)for q,X in loc.items()if X};return max(sum(best[x]for x in com)for com in sets)
 seen=set();npro=0;cases=0
 for l in(h/'eight_dense_motif_witness.dat').open():
  i,idx,T,a,b,eta,rhs,capacity=map(int,l.split());key=(i,idx);assert key not in seen and idx in o0[i];seen.add(key);gs,ct=P[i];j0=1<<len(gs);assert rhs==a*T.bit_count()+b*(30-T.bit_count())-20*eta;tot=0
  for j,v in enumerate(ct):
   if v:tot+=v*coeff(gs,idx,j%j0,T,a-(j>=j0)*eta,b-(j>=j0)*eta)
  assert tot==capacity<rhs,(key,tot,capacity,rhs);npro+=1
 ss={}
 for l in(h/'eight_dense_motif_profile.dat').open():
  i,x,y=map(int,l.split());assert len(o0[i])==x and y==sum((i,j)not in seen for j in o0[i]);ss[i]=y
 assert set(ss)==set(P)and npro==16187
 no=set();new=set()
 for l in(h/'eight_dense_root_flow.dat').open():
  i,z,k,a=map(int,l.split())
  if k>=0 and not ss[k]:
   no.add(i)
   if z==0:new.add(i)
 print('PASS independent connected physical-set replay:',npro,'strict multi-orbit weighted inequalities; independently optimal one-orbit capacity vs arbitrary real weights from exactly',roots.cache_info().currsize,'orbit grids;',coeff.cache_info().currsize,'distinct weighted cells; total eight-direction source charts ruled out',len(no),'beyond former all-edge strict-winner Hall',len(new),'of 151197. Unrestricted extension complexity unchanged.',flush=True)
if __name__=='__main__':go()
