"""Nine true transverse directions, six geometric triples, nonconcurrent three-line pencil pattern 4+3+3. Only the actual 11 failed native rows are used. Three plane normals independent, whence each failure group has a native stress relation, with a nonzero coefficient at every marked vertex. Two-point groups must be antipodes. The two remaining 2x2 marked grids share the same pair of exterior comparator poles."""
from nine_four_split_stress import Krows,group
from pathlib import Path
from construct_ico import build,neg
from itertools import combinations
from collections import Counter,defaultdict
import json
h=Path(__file__).resolve().parent;O=Path('/tmp/ico9sixpure')
def profile():
 tr=list(combinations(range(9),3));R={}
 for i,l in enumerate((O/'rankcharts.dat').open()):
  q=list(map(int,l.split()));assert i not in R and len(q)==86;sub={frozenset(t)for t,v in zip(tr,q[2:])if not v};assert len(sub)==6
  flats=set()
  for a,b,c in sub:flats.add(frozenset([a,b,*[j for j in range(9)if frozenset([a,b,j])in sub]]))
  R[i]=flats
 out=defaultdict(list)
 for l in (O/'reduced.dat').open():
  q=l.split();i,idx,_,z=map(int,q[:4]);word=q[4];flat=R[idx];N,n=map(int,q[5:7]);slots=list(j//2 for j,s in enumerate(word)for _ in range(ord(s)-97));assert len(slots)==len(set(slots))+2==11 and z==0
  sizes=sorted(map(len,flat))
  if sizes==[3]*6:continue
  assert sizes==[3,3,4] and not set.intersection(*map(set,flat))
  cs=[{slots[j] for j in range(11)if mask>>j&1}for mask in map(int,q[7:]) if mask.bit_count()<4];assert len(cs)==n and all(len(t)==3 for t in cs)
  D=[tuple(sorted(Counter(tuple(sorted(t))for t in cs if t<=f).values()))for f in sorted(flat,key=lambda f:(-len(f),tuple(sorted(f))))]
  tail=sorted(D[1:]);key=(n,D[0],tuple(tail))
  if n==12:
   a,b=sorted(i for i in range(9)if slots.count(i)==2);v=[next(t for t in cs if t<=f)for f in flat if len(f)==3];same=len(set(v[0])&set(v[1])&{a,b})>0
  else:same=None
  out[(key,same)].append(i)
 return out
def go():
 V,F=build();anti=[V.index(tuple(map(neg,t)))for t in V];K=Krows();ap={tuple(sorted((i,a))) for i,a in enumerate(anti)};assert len(ap)==15
 assert {(i,j)for i,j in combinations(range(30),2)if all(K[i][a]*K[j][b]==K[i][b]*K[j][a]for a,b in combinations(range(5),2))}==ap and all(any(t)for t in K)
 E=profile();sums=Counter();no=set()
 for (key,same),v in E.items():
  print('shape',key,'same axis light',same,'dictionary count',len(v));n,heavy,light=key
  if n==11:assert heavy==(4,4)and light==((1,),(2,));no.update(v)
  else:
   assert n==12 and heavy==(4,4)and light==((2,),(2,))
   if same:no.update(v)
 def under(w):return tuple(sorted(w))
 it=iter((h/'eight_all_external_poles.dat').open());n,_=map(int,next(it).split());X=[list(map(int,next(it).split()))for _ in range(n)];OK=[]
 for j,z in enumerate(X):
  a=[(i,k)for i,k in enumerate(z[5:]) if 0<=i<k and k==anti[i]]
  if z[1]<4 or not a:continue
  assert len(a)==1;OK.append((j,z[5:],a[0],z[1]))
 assert len(OK)==75
 # Any three selected cells of a 2x2 grid always contain a connected corner. Accept all corners, EVEN if the missing fourth could not be realized as a true native point. Complete grid requires both comparator orders close.
 tag=[set(),set()];W=[set(),set()];cnt=Counter()
 for (ja,a,al,na),(jb,b,bl,nb) in combinations(OK,2):
  if sorted(al)==sorted(bl):continue
  L=set((*al,*bl));Q=set();corn=set()
  for i in range(30):
   j,k=a[i],b[i]
   if j<0 or k<0 or len({i,j,k})<3 or L&{i,j,k}:continue
   corn.add(under([i,j,k]));p=b[j]
   if p>=0 and a[k]==p and len({i,j,k,p})==4 and p not in L:Q.add(under([i,j,k,p]))
  if not Q:continue
  cnt[('square pair',na,nb)]+=1
  for q in Q:
   for t in corn:
    w=under([*L,*q,*t])
    if len(set(w))==11:W[0].add(w);tag[0].add((min(al,bl),max(al,bl),under(q),under(t)));cnt[('11 markers',min(na,nb),max(na,nb))]+=1
   for t in Q:
    w=under([*L,*q,*t])
    if len(set(w))==12:W[1].add(w);tag[1].add((min(al,bl),max(al,bl),min(q,t),max(q,t)));cnt[('12 markers',min(na,nb),max(na,nb))]+=1
 G=group();R=[]
 for k,Z in enumerate(W):
  reps=set();seen=set()
  for t in sorted(Z):
   if t in seen:continue
   o={under(g[a]for a in t)for g in G};assert o<=Z;reps.add(min(o));seen|=o
  R.append(sorted(reps));print('native distinct',k+11,len(Z),'orbits',len(reps))
 T=[]
 for zz,Z in enumerate(tag):
  seen=set();r=[]
  for obj in sorted(Z):
   if obj in seen:continue
   orbit=set()
   for g in G:
    a,b,q,t=tuple(under(g[j]for j in ty)for ty in obj)
    orbit.add((min(a,b),max(a,b),q,t)if zz==0 else(min(a,b),max(a,b),min(q,t),max(q,t)))
   assert orbit<=Z;seen|=orbit;r.append(min(orbit))
  T.append(r);print('labelled light pairs+heavy blocks',zz+11,len(Z),len(r))
 print('counts',cnt);(h/'nine_intersect'/'triangle_pencil_candidates.json').write_text(json.dumps(dict(moment_none=sorted(no),shape_all=sorted(j for v in E.values()for j in v),W11=R[0],W12=R[1],T11=T[0],T12=T[1]),separators=(',',':'))+'\n')
if __name__=='__main__':go()
