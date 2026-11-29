"""Independent bounded-denominator reconstruction of every MAXIMAL original hyperplane mapping to a 5D complete cut. In the two free lift coordinates, all incidence lines have coefficients, RHS in {-1,0,1}; maximality forces two independent such lines. Cramer's rule gives denominator at most 2 and |u|,|v|<=2. Unlike arrangement code, try every pair in the nine-by-nine half-integral grid, including all orders and signs."""
from pathlib import Path
import sys,os,json,numpy as np,subprocess
from functools import lru_cache
from itertools import combinations,product
from seven19_seed_price_replay import E,CUT,cube,oracle,replay as inert
@lru_cache(None)
def blocks(df):
 S=[s for s in range(1,128)if df>>s&1];b={}
 for i in range(8):
  col=tuple(s>>i&1 for s in S);b.setdefault(col,[]).append(i)
 return list(b.values())
@lru_cache(None)
def maskclass(df):
 b=blocks(df);return {df&CUT[tuple(sorted((x[0],y[0])))] for x,y in combinations(b,2)}
X=np.array([[(s>>i)&1 for i in range(8)]for s in range(128)],dtype='i2')
@lru_cache(None)
def grid(df):
 b=blocks(df);assert len(b)==6;P=[v[0]for v in b];free=[(j,Q[0])for Q in b for j in Q[1:]];assert len(free)==2
 a=np.zeros((81*15,8),dtype='i2');n=0
 for i,j in combinations(P,2):
  for p,q in product(range(-4,5),repeat=2):
   a[n,i]=2;a[n,j]=2
   for (u,v),z in zip(free,(p,q)):a[n,u]+=z;a[n,v]-=z
   n+=1
 Z=np.packbits(a@X.T==2,axis=1,bitorder='little').copy().view('u8');H={int(v)+(int(w)<<64)for v,w in Z};cm=maskclass(df);assert len(cm)==15 and all((h&df)in cm for h in H);return H
@lru_cache(None)
def maximal_sources(df):
 b=blocks(df)
 if len(b)==6:return grid(df)
 assert len(b)==7;active=[v[0]for v in b];pair=next(q for q in b if len(q)==2);u,v=pair
 # A maximal original row makes the one free split parameter solve at least one independent 0/±1-slope incidence. Thus the extra coefficient is in {-1,0,1}.
 H=set()
 for i,j in combinations(active,2):
  for k in (-1,0,1):
   c=np.zeros(8,'i2');c[i]+=1;c[j]+=1;c[u]-=k;c[v]+=k
   r=np.packbits(X@c==1,bitorder="little").tobytes();H.add(int.from_bytes(r,"little"))
 assert all((h&df)in maskclass(df)for h in H);return H
@lru_cache(None)
def wedges():
 return {CUT[tuple(sorted((i,j)))]&CUT[tuple(sorted((i,k)))]for i in range(8)for j,k in combinations([v for v in range(8)if v!=i],2)}
def chart(e,f):
 df=(cube^CUT[e])&(cube^CUT[f]);h=grid(df);m=maskclass(df);return h,df,m
def budget(gs,B,special=None):
 if special is None:special={}
 out={}
 for e in gs:
  d=cube^CUT[e];m=maskclass(d);n=7-sum((h&d)in m for h in B)
  if n>0:out[d]=n
  reps=[z[0]for z in blocks(d)];folded={d&CUT[tuple(sorted((i,j)))]:tuple(sorted((i,j)))for i,j in combinations(reps,2)}
  for f in {folded[h&d]for h in B if(h&d)in folded}:
   df=d&(cube^CUT[f]);assert sum((h&df)==0 for h in B)==2
   n=special.get(df,7)-sum((h&df)in maskclass(df)for h in B)
   if n>0:out[df]=n
 return out
def check(cert,tmp,extraF=(),weight_floor=0,literal=()):
 from seven19_harmonic_budget import mass,active,active_mass
 z=Path(tmp);z.mkdir(exist_ok=True,parents=True);o=json.loads(Path(cert).read_text());g=o['g'];gs=[q for j,q in enumerate(E)if g>>j&1];assert 6<=len(gs)<=8;G0=gs;S=[int(h)for h in o['H']];B=[CUT[e]for e in gs]+S
 if o.get("virtual"):
  from seven19_virtual_folds import contexts
  gs=contexts(gs,S)
 special={}
 if o.get('marked_C6'):
  from seven19_c6_tail import target
  special=target(G0,S)
 bb=budget(gs,B,special);F=oracle(B,gs)|set(extraF);L=19-len(B);assert L==o['L'];Z=[(int(d),int(k),int(y))for d,k,y in o['quotas']]
 ac=active(B,L)if o.get('active_mass')else()
 if ac:weight_floor=max(weight_floor,ac[0])
 def src(d):
  if len(blocks(d))==4:
   from seven19_fourfold_lift_grid import sources
   return sources(d)
  if len(blocks(d))>5:return maximal_sources(d)
  from seven19_threefold_lift_grid import grid,arrangement
  H=grid(d);assert H==arrangement(d)
  return H
 if any(len(blocks(d))==5 for d,k,y in Z):
  from seven19_saturated_folds import verify
  for d,k,y in Z:
   if len(blocks(d))!=5:continue
   verify(d,5)
   r=[h&d for h in B];a=r.count(0);assert a in (3,4)
   C=maskclass(d)
   bb[d]=max(0,7+3*(a-3)-sum(h in C for h in r))
 if any(len(blocks(d))==4 for d,k,y in Z):
  from seven19_saturated_folds import verify
  for d,k,y in Z:
   if len(blocks(d))!=4:continue
   verify(d,4)
   C=maskclass(d);r=[h&d for h in B];a=r.count(0);assert a in (4,5,6)
   bb[d]=max(0,5+3*(a-4)-sum(h in C for h in r))
 assert all(bb.get(d)==k and y>0 and len(blocks(d))in(4,5,6,7) for d,k,y in Z)and len({d for d,k,y in Z})==len(Z);D=[max(0,7-sum(h>>i&1 for h in B))for i in range(1,128)];y=o['y'];extra=sum(k*w for d,k,w in Z)
 M,MP=o.get('responder',[0,0]);resp=set()
 if MP:
  from seven19_responder_matching import exact
  m,resp=exact(G0,S,F,weight_floor,True);assert m==M and MP>0;extra+=MP*M
 penalties=[]
 if o.get('loss_caps'):
  from seven19_saturated_folds import verify
  from seven19_partition_constraints import f
  assert len({int(d)for d,n,w in o['loss_caps']})==len(o['loss_caps'])
  for s,n,w in o['loss_caps']:
   d=int(s);b=len(blocks(d));assert 2<=b<=7 and 0<w<=10**7 and 0<n<L
   verify(d,b);assert n==19-f[b-1]-sum(not h&d for h in B)
   extra-=n*w;penalties.append((d,w))
 assert sum(y)+sum(w for d,w in penalties)<2**31-1
 goal=sum(i*j for i,j in zip(D,y))+extra;assert goal==o['goal']and(goal>0 or not penalties);hs=set().union(*(src(d)for d,k,w in Z))|resp;hs-=set(CUT.values());
 if g.bit_count()<8:hs.update(wedges());
 hs=[h for h in hs if h not in literal and mass(h)>=weight_floor and all(h&v for v in F)and(not ac or active_mass(h,ac[1])>=ac[0])];wt=lambda h:sum(w for i,w in enumerate(y,1)if h>>i&1)
 cv={d:maskclass(d)for d,k,w in Z};best=max((wt(h)+sum(w for d,k,w in Z if(h&d)in cv[d])+MP*(h in resp)-sum(w for d,w in penalties if not h&d)for h in hs),default=0);assert L*best<goal,('failed genuine grid price',L*best,goal)
 # All other physical maximal rows have no positive cut reward: price them by a separate full-labelled gather. Price struct uses the positive adjusted target but no geometric bonus.
 inert(cert,z,extra,F,weight_floor,literal,ac,penalties);print('native positive twofold grid',len(Z),len(hs),L*best,goal,flush=True)
if __name__=='__main__':check(*sys.argv[1:])
