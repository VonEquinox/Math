"""Standalone exact Z[phi] construction of all allowed directed native comparison maps and all physical spatial symmetries, no field reduction, temporary chord tables or precomputed group. A collision of two chords arises on one of exactly three pairings of a coplanar four-vertex set."""
from pathlib import Path
from itertools import combinations,permutations
from math import gcd
from collections import defaultdict,Counter
from functools import reduce
import json,sys
h=Path(__file__).resolve().parent;Z=(0,0);I=(1,0)
def a(x,y):return x[0]+y[0],x[1]+y[1]
def s(x,y):return x[0]-y[0],x[1]-y[1]
def m(x,y):return x[0]*y[0]+x[1]*y[1],x[0]*y[1]+x[1]*y[0]+x[1]*y[1]
def sg(z):
 A,B=z;u=2*A+B
 if not u or not B or (u>0)==(B>0):t=u or B
 else:t=(u*u-5*B*B)*(1 if u>0 else -1)
 return (t>0)-(t<0)
def D(v,w):return tuple(map(s,v,w))
def cross(v,w):return tuple(s(m(v[i],w[j]),m(v[j],w[i]))for i,j in[(1,2),(2,0),(0,1)])
def dot(v,w):return reduce(a,map(m,v,w),Z)
def norm(v):
 q=next(x for x in v if x!=Z);c=(q[0]+q[1],-q[1]);raw=[m(x,c)for x in v];g=gcd(*(z for x in raw for z in x));g*=1 if next(x for x in raw if x!=Z)[0]>0 else -1;return tuple((v//g,w//g)for v,w in raw)
def build(where,raw=False):
 V=[tuple(tuple(v)for v in p)for p in json.loads((h.parent/'ico_mining/ico_exact.json').read_text())['vertices']];Q=dot(V[0],V[0]);assert all(dot(p,p)==Q for p in V);T=defaultdict(set);nf=0
 for i,j,k,l in combinations(range(30),4):
  if dot(cross(D(V[j],V[i]),D(V[k],V[i])),D(V[l],V[i]))!=Z:continue
  nf+=1
  for b,c,d in[(j,k,l),(k,j,l),(l,j,k)]:
   u=D(V[b],V[i]);v=D(V[d],V[c]);x=cross(u,v)
   if x==(Z,Z,Z):pole=norm(u+(Z,))
   else:
    f=next(w for w in range(3)if x[w]!=Z);den=x[f];t=cross(D(V[c],V[i]),v)[f];assert t!=Z and t!=den
    if sg(m(t,s(t,den)))<0:continue
    pole=norm(tuple(a(m(den,k),m(t,q))for k,q in zip(V[i],u))+(den,))
   T[pole].update([tuple(sorted((i,b))),tuple(sorted((c,d)))])
 assert Counter(map(len,T.values()))=={2:1980,3:140,4:30,5:72,13:15};maps=[];S=set()
 for pole,edges in sorted(T.items()):
  p=pole[:3];v=pole[3];s0=sg(v);signs=[sg(s(dot(x,p),m(Q,v)))*(s0 or 1)for x in V];P={i if signs[i]>0 else j:j if signs[i]>0 else i for i,j in edges};assert len(P)==len(edges)and all(signs[i]>0 and signs[j]<0 for i,j in P.items())
  for f in [P,{v:k for k,v in P.items()}]:maps.append(f);S.update(combinations(sorted(f.items()),4))
 g0=V[0][0];assert V[0]==(g0,Z,Z) and V[2]==(Z,g0,Z)and V[4]==(Z,Z,g0);lookup={tuple(m(g0,k)for k in t):i for i,t in enumerate(V)};G=set()
 for x,y,z in permutations(V,3):
  if dot(x,y)!=Z or dot(x,z)!=Z or dot(y,z)!=Z:continue
  cols=list(zip(x,y,z));w=[tuple(dot(p,q)for q in cols)for p in V]
  if all(t in lookup for t in w):G.add(tuple(lookup[t]for t in w))
 assert len(G)==120;assert len(S)==22230;nr=len(S);R=[]
 while S:
  e=min(S);orb={tuple(sorted((g[i],g[j])for i,j in e))for g in G};assert orb<=S;S-=orb;R.extend(permutations(e))
 assert len(R)==4824;(where/'maps').write_text(str(len(maps))+'\n'+'\n'.join(' '.join(str(f.get(j,-1))for j in range(30))for f in maps)+'\n');(where/'seeds').write_text(' '.join(str(t)for p in V for x in p for t in x)+'\n'+str(len(R))+'\n'+'\n'.join(' '.join(str(a)for q in e for a in q)for e in R)+'\n');print('PASS first-principles geometry: all supporting chord arrangements',nf,'cyclic native four-sets; exterior poles',len(T),'actual orthogonal spatial symmetries',len(G),'literal sets',nr,'physical orbit labelled anchors',len(R),flush=True)
if __name__=='__main__':build(Path(sys.argv[1]))
