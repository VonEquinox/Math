"""Exploit automorphisms of a fixed known cut graph; no invariance of the
unknown solution is assumed. Fix a whole low-multiplicity group by multiset orbits."""
from itertools import combinations,permutations,combinations_with_replacement
from collections import Counter
from pathlib import Path
import numpy as np,sys,hashlib
src,out=sys.argv[1:3];S=[i for i in range(1,128) if i.bit_count()<=3];idx={a:i for i,a in enumerate(S)};E=list(combinations(range(7),2))
H=np.fromfile('nonedge.bin','<u8');ids={int(v):j for j,v in enumerate(H)}
glist=[int(l.split()[1]) for l in open('six7.graphs')]
def action(g,mask):
 w=sum(1<<g[i] for i in range(7) if mask>>i&1);return w if w.bit_count()<=3 else w^127
def move(m,tr):
 q=0
 while m:b=m&-m;q|=1<<tr[b.bit_length()-1];m^=b
 return q
of=open(out,'w')
for ln in open(src):
 x=list(map(int,ln.split()));i,oi,n=x[:3];groups=[];ct=[];types=[];j=3+3*n
 for k in range(n):
  t,c,sz=x[3+3*k:6+3*k];types.append(t);ct.append(c);groups.append(x[j:j+sz]);j+=sz
 fixed=min(range(n),key=lambda t:(ct[t],len(groups[t])));G={(u,v) for e,(u,v) in enumerate(E) if glist[i]>>e&1};gps=[]
 for g in permutations(range(7)):
  if {tuple(sorted((g[u],g[v]))) for u,v in G}!=G:continue
  tr=[idx[action(g,s)] for s in S]
  m={}
  for k,gs in enumerate(groups):
   for j in gs:m[j]=ids[move(int(H[j]),tr)]
   if {m[j] for j in gs}!=set(gs):break
  else:gps.append(m)
 candidates=[]
 for k,group in enumerate(groups):
  if ct[k]!=1 or len(group)<2:continue
  left=set(group);orbit_n=0
  while left:
   j0=next(iter(left));imset={tr[j0] for tr in gps};left-=imset;orbit_n+=1
  candidates.append((orbit_n/(1+__import__('math').log(len(group)))**1.5,orbit_n,-len(group),k))
 if candidates:fixed=min(candidates)[-1]
 A=set(combinations_with_replacement(groups[fixed],ct[fixed]));start=len(A);eq=0;num=0
 while A:
  a=min(A);orbit={tuple(sorted(tr[j] for j in a)) for tr in gps};assert orbit<=A;A-=orbit;eq+=len(orbit)
  cn=[(t,c,g) for k,(t,c,g) in enumerate(zip(types,ct,groups)) if k!=fixed]
  cn+=[(1000+q,c,[q]) for q,c in sorted(Counter(a).items())]
  h0=[i,oi*10000+num,len(cn)];h1=[]
  for t,c,g in cn:h0.extend([t,c,len(g)]);h1+=g
  of.write(' '.join(map(str,h0+h1))+'\n');num+=1
 assert eq==start;print('graph',i,'profile',oi,'group',len(gps),'fixed type',types[fixed],'labeled options',start,'complete multiset orbits',num)
