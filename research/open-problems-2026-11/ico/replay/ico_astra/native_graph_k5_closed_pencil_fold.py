"""Genuine exact folds on the all-one K5 residual, fingerprint successful chains. State is ordinary row/column selections. Reflection identities are checked over Q(phi) first. Lower bounds are NOT inferred from failure of this search."""
from native_graph_k5_rank4_hull import *
from itertools import count
from heapq import heappop,heappush
from fractions import Fraction
from collections import Counter
from functools import reduce
h=Path(__file__).resolve().parent;t=h/'nativeGraph';J=X['columns'];E=sorted(V);M=[[r[j]for j in E]for r in Y];R=len(M);N=len(E);plus=lambda x:x if sign(x)>0 else O;sumq=lambda r:reduce(add,r,O)
W=[[div(x,sumq(r))for x in r]for r in M];rows=list(map(tuple,W));S={};G=[];src=json.load((t/'forced233699955_1.json').open());m=src['m']
for l in(h/'eleven_native/H3target.dat').open():
 g=list(map(int,l.split()))
 if sum(1<<g[j]for j in range(30)if m>>j&1)!=m:continue
 jc=tuple(E.index(J.index(g[J[j]]))for j in E);rt=[tuple(r[j]for j in jc)for r in W];assert all(v in rows for v in rt);rp=tuple(rows.index(v)for v in rt);G.append((rp,jc))
 if any(jc[jc[j]]!=j for j in range(N)):continue
 D=[[sub(r[j],r[jc[j]])for j in range(N)]for r in W]
 if matrix_rank(D)!=1:continue
 u0,v0=next((i,j)for i,q in enumerate(D)for j,x in enumerate(q)if x!=O);a=[r[v0]for r in D];b=[div(q,D[u0][v0])for q in D[u0]];assert all(mul(a[i],b[j])==D[i][j]for i in range(R)for j in range(N))
 for rot in (False,True):
  c=[neg(q)if rot else q for q in a];d=[neg(q)if rot else q for q in b];im=tuple(rp[i]if sign(q)<0 else i for i,q in enumerate(c));jm=tuple(jc[j]if sign(q)>0 else j for j,q in enumerate(d));assert all(W[i][j]==add(W[im[i]][jm[j]],add(mul(plus(c[i]),plus(d[j])),mul(plus(neg(c[i])),plus(neg(d[j])))))for i in range(R)for j in range(N));S[im,jm]=(c,d)
assert len(G)==20
print('r4 exact group',len(G),'signed reflection folds',len(S),flush=True)
def action(g,v):return sum(1<<g[k]for k in range(len(g))if v>>k&1) if len(set(g))==len(g)else reduce(int.__or__,(1<<g[k]for k in range(len(g))if v>>k&1),0)
def can(b,c):return min((action(g,b),action(f,c))for g,f in G)
def mask(u,z):return sum(1<<i for i,v in enumerate(u)if sign(v)==z)
A=[]
for k,((rp,cp),(a,b))in enumerate(S.items()):A.append((rp,cp,mask(a,1),mask(a,-1),mask(b,1),mask(b,-1)))
root=((1<<R)-1,(1<<N)-1);q=[(0,*root,())];done={can(*root):0};best=99;fr=[];dist={};hist=Counter()
while q:
 d,u,v,steps=heappop(q);cn=can(u,v)
 if done[cn]!=d or cn in dist:continue
 dist[cn]=(d,u,v,steps);hist[d]+=1;score=d+min(u.bit_count(),v.bit_count())
 if score<best:best=score;print('upper',score,'fold source shapes',str(steps),u.bit_count(),v.bit_count(),flush=True)
 for k,(rp,cp,pr,mr,pc,mc)in enumerate(A):
  s=action(rp,u);w=action(cp,v);dt=d+int(bool(u&pr and v&pc))+int(bool(u&mr and v&mc))
  if dt>7 or (u,v)==(s,w):continue
  cn2=can(s,w)
  if dt<done.get(cn2,100):done[cn2]=dt;heappush(q,(dt,s,w,(*steps,k)))
print('all cost<=7 H3 reflection-fold states',len(dist),'cost histogram',dict(hist),'upper',best,flush=True);(t/'K5rank4Fold.json').write_text(json.dumps({'best':best,'ext':E,'folds':[[list(r),list(c)]for r,c in S],'states':list(dist.values())},separators=(',',':')))
