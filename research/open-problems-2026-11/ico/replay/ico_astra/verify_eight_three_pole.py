"""Independently multiply exact pair-allowed relations in a single fixed physical frame. Explicit Hall-cut bounds, or a direct enumeration of the complete eight possible real mate locations, verify every compatibility triple for the 505 fully refuted profiles. This needs the full pair/projection certificates, not just proofs of its 407 already empty profiles."""
from pathlib import Path
from itertools import combinations,permutations
from functools import lru_cache
from collections import Counter
import numpy as np,sys
h=Path(__file__).resolve().parent
def go():
 full=any(p.exists()and'PASS every one of all 134,122'in p.read_text()for p in (h/'eight_external_pair_all_independent.log',h/'eight_external_pair_all_independent_v2.log'));trows=[list(map(int,l.split()))for l in(h/'eight_all_external_poles.dat').open()];n,L=trows[0];po=trows[1:1+n];C=trows[1+n:];tab=np.loadtxt(h/'eight_exterior_pair_orbit_index.dat',dtype=int);roots=[];seen=set()
 for i in range(n):
  if tab[i,i]not in seen:roots.append(i);seen.add(tab[i,i])
 assert len(roots)==8 and len(seen)==8;P=[]
 for l in(h/'eight_external_pair_status.dat').open():
  i,m,*z=map(int,l.split());assert i==len(P);t=np.zeros(L,bool);t[z]=True;P.append(t)
 source=list(tuple(map(int,l.split()[1:]))for l in(h/'eight_external_source_profiles.dat').open());sindex={s:i for i,s in enumerate(source)}
 @lru_cache(128)
 def M(i,sw):return P[i][tab.T if sw else tab]
 @lru_cache(None)
 def geom(a,b,c):
  cap=[p[3:5]for p in(po[a],po[b],po[c])];r=[p[5:]for p in(po[a],po[b],po[c])];den=[0]*27
  for j in range(30):den[sum(3**d*(1 if p[0]>>j&1 else 2 if p[1]>>j&1 else 0)for d,p in enumerate(cap))]+=1
  cr=set()
  for j in range(30):
   w={0:j};ok=True
   for k in sorted(range(1,8),key=int.bit_count):
    z={r[d][w[k^(1<<d)]]for d in range(3)if k>>d&1}
    if len(z)!=1 or next(iter(z))<0 or next(iter(z))in w.values():ok=False;break
    w[k]=z.pop()
   if ok:cr.add(frozenset(w.values()))
  return den,len(cr)
 ax=[[s//3**d%3 for d in range(3)]for s in range(27)];adj=[sum(1<<i for i,q in enumerate(ax)if all(a in(0,b)for a,b in zip(x,q)))for x in ax];u=[sum((v!=0)<<d for d,v in enumerate(q))for q in ax]
 cert={}
 for l in(h/'eight_three_pole_hall.dat').open():
  s=list(map(int,l.split()));i,m=s[:2];assert len(s)==2+4*m;cert[i]={tuple(s[k:k+3]):s[k+3]for k in range(2,len(s),4)}
 prof=[];bad={int(v[0]):int(v[2])for l in(h/'eight_three_pole_status.dat').open()if(v:=l.split())and v[1]=='1'};assert set(cert)==set(bad);examples=0
 for l in(h/'eight_three_pencil_profiles.dat').open():
  i,*s=map(int,l.split());pairs=list(zip(s[:6:2],s[1:6:2]));v=s[6:];prof.append(tuple(v));N=sum(c*(1<<(j%8).bit_count())for j,c in enumerate(v));hs=sum(c*(1<<j.bit_count())for j,c in enumerate(v[:8]));lb=max(0,v[7]+v[15]-(N-30),v[7]-(hs-10))
  for (a,b),(rid,sw)in zip(combinations(range(3),2),pairs):
   d=3-a-b;w=tuple(v[s+j]+2*v[s+j+(1<<d)]for s in(0,8)for t in range(4)for j in[(t&1)<<a|(t>>1)<<b]);w2=tuple(w[k]for k in(0,2,1,3,4,6,5,7));assert sindex[min(w,w2)]==rid and (w2<w)==sw
  if i not in bad:continue
  ab,ac,bc=(M(*p)for p in pairs);available=set()
  for a in roots:
   q=np.nonzero(ab[a,:,None]&ac[a,None,:]&bc);available.update((a,int(x),int(y))for x,y in zip(*q))
  assert available==set(cert[i]) and bad[i]==(not available);examples+=len(available)
  for k,f in cert[i].items():
   den,cub=geom(*k)
   if f==-1:assert cub<lb;continue
   assert 0<f<(1<<27);D=sum(t for j,t in enumerate(den)if f>>j&1);k0=[j for j in range(27)if adj[j]&f];assert D>sum(v[u[j]] for j in k0)+min(20,sum(v[8+u[j]]for j in k0))
 # Recover all 44,886 literal source charts' anonymous three-group censes, including the harmless S3 relabelling.
 keys={p:i for i,p in enumerate(prof)};src={int(i):int(j)for l in(h/'eight_three_pencil_source_map.dat').open()for i,j in[l.split()]};found=0;nst=0
 for l in(h/'eight_reduced_30.dat').open():
  v=l.split();i,z=int(v[0]),int(v[2]);N,ns=map(int,v[4:6]);C=tuple(map(int,v[6:]));G=[];p=z
  for c in v[3]:
   m=ord(c)-97
   if m>=2:
    rr=[q for q in C if q>>p&1]
    if max(len(rr)-N+30,sum(x.bit_count()<=3 for x in rr)-ns+10)>=3:
     G.append(p)
     if m>=4:G.append(p+2)
   p+=m
  if len(G)<3:assert i not in src;continue
  assert len(G)==3;found+=1;a=[0]*16
  for q in C:
   if all(not q>>(p+1)&1 for p in G):a[sum((q>>p&1)<<j for j,p in enumerate(G))+8*(q.bit_count()>3)]+=1
  ori=min(tuple(a[sum((j>>k&1)<<y for k,y in enumerate(x))+s]for s in(0,8)for j in range(8))for x in permutations(range(3)));assert keys[ori]==src[i];nst+=src[i]in bad
 assert found==44886 and len(bad)==505 and sum(bad.values())==498
 print('Verified frame-specific literal data, conditional base-all rechecked?',full,'505 impossible of 3396 three-pair profiles; actual source charts',nst,'of',found,'literal surviving two-shore assignments all eliminated',examples,flush=True)
 if full:print('PASS complete independent three-pole frame and all underlying actual polar-half pair assignments.',flush=True)
if __name__=='__main__':go()
