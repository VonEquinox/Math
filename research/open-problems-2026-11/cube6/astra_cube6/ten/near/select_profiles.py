from itertools import permutations,combinations
from collections import Counter
from pathlib import Path
import numpy as np
H=np.fromfile('nonedge.bin','<u8');ix={int(h):i for i,h in enumerate(H)};V=[x for x in range(1,128)if x.bit_count()<=3];I={v:i for i,v in enumerate(V)};E=list(combinations(range(7),2));G=920;mask=int(list(open('six10.graphs'))[G].split()[1]);pg={}
for q in permutations(range(7)):
 m=sum(1<<E.index(tuple(sorted([q[u],q[v]])))for i,(u,v)in enumerate(E)if mask>>i&1)
 if m not in pg:
  inv=[q.index(i)for i in range(7)];pg[m]=[I[sum(1<<inv[j] for j in range(7) if v>>j&1)]for v in V]
f=open('g920.reg');g,h,k,m=map(int,next(f).split());next(f);next(f);O={}
for l in f:
 b=list(map(int,l.split()));ids=b[k+2:]
 for j in ids:O[j]=min(ids)
coll=Counter();cache={}
for l in open('../../../.research-runs-q10/freegood1'):
 _,_,m,*s=map(int,l.split())
 if m not in pg:continue
 orbs=[]
 for j in s:
  key=m,j
  if key not in cache:cache[key]=ix[sum(1<<pg[m][i] for i,v in enumerate(V)if int(H[j])>>i&1)]
  orbs.append(O[cache[key]])
 coll[tuple(sorted(orbs))]+=1
print('seed orbits profiles',len(coll),'seed count',sum(coll.values()),flush=True)
# exact profiles within 2 changes; indexes by support submultisets, allowing duplicates
near=[set(),set(),set()]
for z in coll:
 for i in range(3):near[i].update(combinations(z,len(z)-i))
fout=[open('g920-dist%d.in'%i,'w')for i in range(3)];counts=Counter()
for line in open('g920-count.in'):
 u=list(map(int,line.split()));g,o,n=u[:3];at=3+3*n;z=[]
 for i in range(n):
  t,q,l=u[3+3*i:6+3*i];j=u[at];at+=l;z.extend([O[j]]*q)
 z.sort()
 for i in range(3):
  if any(key in near[i] for key in combinations(z,10-i)):
   counts[i]+=1;fout[i].write(line);break
for f in fout:f.close()
print('allowed high-overlap catalogue',counts,flush=True)
