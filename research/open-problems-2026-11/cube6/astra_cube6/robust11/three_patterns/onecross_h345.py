"""After exact singleton rigidity, having one crossing cut leaves room for at most one other non-double non-2111: every such orig-unit uses at least 2 of the crossing cut's three units of the B single vs complemented B-single bucket. Enumerate all corresponding full shape families."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement,product,permutations
from collections import defaultdict,Counter
from functools import lru_cache
import subprocess,numpy as np,sys
p=Path(__file__).resolve().parent;o=p/'onecross_h345';o.mkdir(exist_ok=True)
Y={a[0]:tuple(a[3:])for l in(p/'pair-mitm-bil.in').read_text().splitlines()[1:63]if(a:=list(map(int,l.split())))};ga=(p/'fixed-cut-one.in').read_text().splitlines()[:73];F=(1,0,1,0,0,0,0)
def lev(s):
 a=(s&3).bit_count();b=(s&~3).bit_count()
 if a==2:a=0;b=5-b
 elif a==1:b=min(b,5-b)
 return b-1 if not a else b+4
def add(u,v):return (u[0]^v[0],sum(((((u[1]>>(4*i))&15)+((v[1]>>(4*i))&15))%5)<<(4*i)for i in range(6)),(u[2]+v[2])%12,u[3]+v[3],u[4]+v[4])
def neg(u):return(u[0],sum((-((u[1]>>(4*i))&15)%5)<<(4*i)for i in range(6)),(-u[2])%12,-u[3],-u[4])
def hit(c,s):return int(sum(c[i]for i in range(6)if s>>i&1)==1)
def wt(s):return (0,10,2,1)[min(s.bit_count(),7-s.bit_count())]
@lru_cache(None)
def feature(c):
 a=[0]*7;z=(0,0,0,0,0);v=[]
 for s in range(64):
  w=hit(c,s);v.append(w if s in Y else 0)
  if w and s in Y:a[lev(s)]+=1;z=add(z,Y[s])
 return a,z,np.array(v,dtype=np.int16)
classes=defaultdict(list);D2111=[];shape={};qd=feature(F)[0]
for z in combinations_with_replacement(range(7),5):
 c=tuple(1-z.count(j)for j in range(7));q,sg,raw=feature(c);g=q[3]-q[0];k=tuple(sorted(c[:2])+sorted(c[2:]));t=bool(hit(c,3))
 if g==0:
  if t:D2111.append(c)
 elif g in(-2,-3):classes[k].append(c)
 elif g>0:assert g==3
assert len(D2111)==60
edges=list(combinations(range(2,7),2));dirs=defaultdict(dict);eds={}
for c in D2111:
 b=tuple(j for j in range(2,7)if c[j]==0);a=c[:2].index(1);dirs[edges.index(b)][a]=c
for e,b in enumerate(edges):
 cs=[c for c in D2111 if tuple(j for j in range(2,7)if c[j]==0)==b];assert len({feature(c)[1]for c in cs})==1;eds[e]=feature(cs[0])[1]
uu=feature(D2111[0])[0];G=[(0,1,2,*v)for v in permutations((3,4,5,6))];bedge=[[edges.index(tuple(sorted((g.index(a),g.index(b)))))for a,b in edges]for g in G];base=np.array([11-hit(F,s)if s in Y else 0 for s in range(64)],np.int16)
allkey=[None]+sorted(classes);jobs=[]
for h in (5,4,3):
 for ki,k in enumerate(allkey):
  cc=classes[k]if k is not None else [None];isth=bool(k is not None and hit(k,3));t=h-1-int(isth);nsub=(k is not None);T=26-t-nsub
  q=[x+t*b+(feature(k)[0][j]if k else 0)for j,(x,b)in enumerate(zip(qd,uu))];g=q[3]-q[0];beta=q[2]-q[1];pr=o/f'h{h}s{ki}';cf=Path(str(pr)+'-orbits.txt');subprocess.run([str(p/'crosscut_fixed_census'),str(cf),str(T),*map(str,q)],check=True,stdout=subprocess.DEVNULL);ls=cf.read_text().splitlines();ls=[l for l in ls if not l.startswith('N')or(l.split()[11]=='0'and l.split()[15]=='0')];cf.write_text('\n'.join(ls)+'\n');cnt=[l.split()for l in ls if l.startswith('N')];E=sorted(set(tuple(map(int,v[11:]))for v in cnt));caps=max((int(v[1])for v in cnt),default=0),max((int(v[2])+int(v[7])for v in cnt),default=0);assert caps[0]<=3 and caps[1]<=6 and len(E)<=53;print(h,ki,'special',k,'through?',isth,'2111 count',t,'shape vec',len(cnt),'buckets',len(E),flush=True)
  if not E:continue
  sig=[];raws=[];bym=defaultdict(list);cz={c:i for i,c in enumerate(cc)};bedlist=list(combinations_with_replacement(range(10),t))
  for ed in bedlist:
   z=(0,0,0,0,0)
   for e in ed:z=add(z,eds[e])
   for j,c in enumerate(cc):
    s=neg(add(z,feature(c)[1]))if c else neg(z);raws.append((ed,j));sig.append(s);bym[s].append(len(raws)-1)
  tx=sorted(bym);id0={a:i for i,a in enumerate(raws)};isg={s:i for i,s in enumerate(tx)};seen=set();can=[]
  for j,s in enumerate(tx):
   if j in seen:continue
   ed,z=raws[bym[s][0]];c=cc[z];oo={isg[sig[id0[tuple(sorted(bedge[jj][e]for e in ed)),cz[tuple(c[t]for t in gg)]if c else 0]]]for jj,gg in enumerate(G)};assert j in oo and not(oo&seen);seen|=oo;can.append(min(oo))
  assert len(seen)==len(tx)
  with Path(str(pr)+'-compact.in').open('w')as f:
   f.write('\n'.join(ga)+'\n');print(len(tx),g,beta,file=f)
   for s in tx:print(*s,file=f)
   print(len(can),file=f);print(*can,file=f);print(len(E),file=f)
   for e in E:print(*e,file=f)
  # Normals below use just one permissible choice of negative B per (active quartet,A); all negative-B choices have identical constant,sixth,fourth Walsh. If any fourth survivor appears, restore every negative-B choice before a lower NO.
  views=[];xp=[];lowmeta=[];vn=0
  for sg in tx:
   ll=[]
   for ixr in bym[sg]:
    ed,j=raws[ixr];c=cc[j];ks=sorted(Counter(ed).items());b0=base-(feature(c)[2]if c else 0)
    for ww in product(*(range(m+1)for e,m in ks)):
     be=b0.copy();cntz=[]
     for nn,(e,m) in zip(ww,ks):
      for ar,nr in [(0,nn),(1,m-nn)]:
       for _ in range(nr):be-=feature(dirs[e][ar])[2];cntz.append((e,ar))
     ll.append(vn);vn+=1;views.append(be);lowmeta.append((c,tuple(cntz)))
   xp.append(ll)
  with Path(str(pr)+'-expand.in').open('w')as f:
   print(len(tx),file=f)
   for l in xp:print(len(l),*l,file=f)
  with Path(str(pr)+'-normal.in').open('w')as f:
   print(vn,T,file=f)
   for v in views:print(*v,file=f)
  Path(str(pr)+'-lowmeta.txt').write_text('\n'.join(map(str,lowmeta))+'\n');jobs.append((len(E)*max(1,len(tx)/len(can)),f'h{h}s{ki}'))
(o/'jobs.txt').write_text(' '.join(k for _,k in sorted(jobs))+'\n')
