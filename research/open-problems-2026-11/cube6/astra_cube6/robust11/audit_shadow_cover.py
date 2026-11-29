"""Independent double-coset size accounting for every fixed-cut/weak-mark pair and every original signed multiplicity family; reconcile all input and exact terminal keys."""
from pathlib import Path
from itertools import permutations
from math import comb,factorial
from collections import Counter,defaultdict
import sys,json
p=int(sys.argv[1]);m=21-p;stem=sys.argv[2];split=sys.argv[3];logs=sys.argv[4:];mats=lambda f:[list(map(int,l.split()))for l in Path(f).read_text().splitlines()];orig={a[0]:a for a in mats(f'p{p}global.in')};legal={i for i,z in orig.items()if z[4]==0 and not(z[2]in (7,14)and z[3]in (0,5))};assert legal=={z[0]for z in mats(f'p{p}-necessary.in')};
if split=='selected':
 L=json.loads(Path(f'p{p}-shadow-select.json').read_text());assert set(map(int,L))==legal;legal={i for i in legal if L[str(i)]==['not-yet']}
else:assert split=='full'
P=[]
for pi in permutations(range(7)):
 f=[0]*128
 for i in range(1,128):f[i]=f[i&(i-1)]|1<<pi[(i&-i).bit_length()-1]
 P.append(f)
f=Path(stem+'.in').open();nt=int(next(f));hdr=[next(f)for i in range(nt)];assert nt==6;N=int(next(f));ks=[];obs=defaultdict(set);graphs={};orbs={};sizes=Counter()
for ll in f:
 v=list(map(int,ll.split()));g,q,mm=v[:3];assert mm==m and q in legal;F=tuple(v[3:3+m]);u,w,n=v[3+m:6+m];h=tuple(v[6+m:]);assert len(h)==2*n and len(set(F))==m and F==tuple(sorted(F))and all(e.bit_count()==2 for e in F);z=[0]*7;z[6]=p
 for t,k in zip(h[::2],h[1::2]):assert not z[t] and k>0;z[t]=k
 sy=(1 if u==w else 2)if w.bit_count()==1 else (3 if w&u else 6)if w.bit_count()==2 else (7 if w&u else 14);assert u.bit_count()==1 and orig[q][2]==sy and orig[q][-7:]==z;mark=tuple(sorted([u,w]));assert (F,mark)not in obs[q];obs[q].add((F,mark))
 if F not in graphs:
  imgs=[tuple(sorted(j[e]for e in F))for j in P];assert min(imgs)==F;graphs[F]=(g,[j for j,i in zip(P,imgs)if i==F]);
 assert g==graphs[F][0];
 if (F,mark)not in orbs:
  vv=[tuple(sorted((j[u],j[w])))for j in graphs[F][1]];assert min(vv)==mark;stab=sum(x==mark for x in vv);assert factorial(7)%stab==0;orbs[F,mark]=factorial(7)//stab
 sizes[q]+=orbs[F,mark];ks.append((g,q,u,w))
assert N==len(ks) and set(sizes)==legal and len({g for g,_ in graphs.values()})==len(graphs);ny={1:7,2:21,3:42,6:105,7:105,14:140}
for q in legal:assert sizes[q]==comb(21,m)*ny[orig[q][2]]
D={};nodes=0
for ff in logs:
 if not Path(ff).exists():continue
 for l in Path(ff).read_text().splitlines():
  v=l.split();
  if not v or not v[0].isdigit():continue
  i=int(v[0]);assert v[1]=='graph'and v[3]=='profile'and v[5]=='fail'and v[-2:]==['status','EXHAUSTED'] and ks[i]==tuple(map(int,[v[2],v[4],v[6],v[7]]));
  if i not in D:D[i]=ff;nodes+=int(v[v.index('nodes')+1]);
openC=Counter(ks[i][0]for i in range(N)if i not in D);openQ=Counter(ks[i][1]for i in range(N)if i not in D);print('complete signed graph-orbit mass',p,len(graphs),'graphs',len(legal),'signed types',N,'marked instances',sum(sizes.values()),'labelled equivalent systems');print('terminal ledger',len(D),'of',N,'closed; remaining',N-len(D),'in',len(openC),'graphs and',len(openQ),'signed types; certified terminal nodes',nodes);print('remaining graph census',dict(sorted(openC.items())));print('remaining signed types',dict(sorted(openQ.items())));
