"""Independent status-specific determinant and orbit audit for the five-node ReLU reduction; coordinates rebuilt by direct exact ratio per physical row. Distinguish all admissible/strict conservatively by testing interpolation vertices, not floating point or fixed representative parameter values."""
import json
from pathlib import Path
from itertools import combinations
from fractions import Fraction
from math import lcm
from collections import Counter
from residual_screen import sign,mul,sub,div
p=Path(__file__).resolve().parent;d=p/'nativeGraph';Z=json.load((d/'forced233699955_1.json').open());X=[[tuple(z)for z in r]for r in Z['S']];Y=[{j for j,q in enumerate(v)if any(q)}for v in X];hinge=[i for i,s in enumerate(Y)if len(s)==10];assert len(hinge)==2 and not Y[hinge[0]]&Y[hinge[1]];Q=[];io=[];O=(0,0);vary=[]
for i,s in enumerate(X):
 if i in hinge:continue
 A=[j for j in hinge if Y[j]<=Y[i]];assert len(A)<=1;off=s.copy()
 if A:
  H=X[A[0]];ts=[div(u,h)for u,h in zip(s,H)if h!=O];cap=ts[0]
  for u in ts[1:]:
   if sign(sub(u,cap))<0:cap=u
  off=[sub(u,mul(cap,h))for u,h in zip(s,H)];assert all(sign(u)>=0 for u in off);vary.append(len(Q))
 den=lcm(*(Fraction(v).denominator for row in(s,off)for a in row for v in a));Q.append([[tuple(int(v*den)for v in a)for a in row]for row in(s,off)]);io.append(i)
assert len(vary)==12
with(d/'K5pairAtlas.dat').open()as r:
 n,m,nv,nf,plus,minus=map(int,r.readline().split());assert (n,m,nv)==(22,30,12)and set((plus,minus))=={sum(1<<j for j in Y[t])for t in hinge}
 for i in range(22):
  g,a,b=map(int,r.readline().split());assert g==(vary.index(i)if i in vary else -1);assert [a,b]==[sum(1<<j for j,z in enumerate(w)if z!=O)for w in Q[i]]
 tab={};L=[]
 for k in range(nf):
  a,b,*t=map(int,r.readline().split());assert a<b and(a,b)not in tab;tab[a,b]=t
 na=int(r.readline());A={}
 for k in range(na):
  i,nn,*c=map(int,r.readline().split());assert len(c)==nn;A[i]=c
 assert not r.read().strip()
P=[i for i in range(660)if Q[i//30][0][i%30]!=O];PS=set(P);enc=lambda i,j:30*i+j
for e,f in combinations(P,2):
 i,u=divmod(e,30);j,v=divmod(f,30)
 if i==j or u==v or enc(i,v)not in PS or enc(j,u)not in PS:continue
 aa=[[mul(Q[i][s][u],Q[j][t][v])for t in(0,1)]for s in(0,1)];bb=[[mul(Q[i][s][v],Q[j][t][u])for t in(0,1)]for s in(0,1)];out=[]
 for den in (1,2,4):
  hy=[[sign(sub(aa[s][t],(den*bb[s][t][0],den*bb[s][t][1])))for t in(0,1)]for s in(0,1)];H=0
  for s in range(2):
   for t in range(2):
    if hy[s][t]>0 and min(hy[x][y]for x in range(s,2)for y in range(t,2))>=0:H|=1<<(2*s+t)
  out.append(H)
 assert out==tab.pop((e,f),[0]*3)
assert not tab and len(A)==292
C=Z['columns'];GG=[list(map(int,l.split()))for l in(p/'eleven_native/H3target.dat').open()];m=Z['m'];maps=[];R=[]
N=lambda w:tuple(div(q,next(x for x in w if x!=O))for q in w);norm=[N(q[0])for q in Q]
for g in GG:
 if sum(1<<g[j]for j in range(30)if m>>j&1)!=m:continue
 c=[C.index(g[j])for j in C];pr=[]
 for i,(hi,lo)in enumerate(Q):
  dst=norm.index(N([hi[j]for j in c]));j=next(j for j in range(30)if Q[dst][0][j]!=O);rat=div(hi[c[j]],Q[dst][0][j]);assert sign(rat)>0 and all(lo[c[j]]==mul(rat,Q[dst][1][j])for j in range(30));pr.append(dst)
 assert sorted(pr)==list(range(22));maps.append([vary.index(pr[j])for j in vary])
assert len(maps)==20;orb=json.load((d/'K5capOrbits.json').open())['orbits'];used=set();T={}
for i,z in orb:
 a={sum(1<<g[j]for j in range(12)if i>>j&1)for g in maps};assert a==set(z)and i==min(a)and not(used&a);used|=a;T[i]=len(a);ax=A[i];S={j for j in P if Q[j//30][int((i>>vary.index(j//30))&1)if j//30 in vary else 0][j%30]!=O};assert set(ax)<=S and all(30*(e//30)+f%30 not in S or 30*(f//30)+e%30 not in S for e,f in combinations(ax,2))
assert used==set(range(4096));print('PASS full exact endpoints and physical numerator-product inequalities, independent status flags incl nonsaturated open endpoint for all 292 genuine projective cap orbits; every one of 4096 statuses covered and every used true fool set explicitly checked.',flush=True)
