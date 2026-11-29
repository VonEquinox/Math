"""One given crossing cut is fixed, and it is the only sheet hitting q. Allocate all other orig-unit non-double sheets as (0,m) objects in the two-anchor budgets."""
from pathlib import Path
from itertools import permutations
from collections import Counter,defaultdict
from functools import lru_cache
import numpy as np,sys
p=Path(__file__).resolve().parent;src=(p/'pair_mitm_prepare.py').read_text()
exec(src[:src.index('assert len(ss)==243')])
Y={int(l.split()[0]):tuple(map(int,l.split()[3:]))for l in (p/'pair-mitm-bil.in').read_text().splitlines()[1:63]}
def add(u,v):return (u[0]^v[0],sum(((((u[1]>>(4*i))&15)+((v[1]>>(4*i))&15))%5)<<(4*i)for i in range(6)),(u[2]+v[2])%12,u[3]+v[3],u[4]+v[4])
def neg(u):return(u[0],sum((-((u[1]>>(4*i))&15)%5)<<(4*i)for i in range(6)),(-u[2])%12,-u[3],-u[4])
def sg(M):
 a=(0,0,0,0,0)
 for t in V:
  if M[t]:a=add(a,Y[t])
 return a
fixed=(1,0,1,0,0,0,0);fc=(x@fixed[:6]==1);base=sg(fc)
for y in Y.values():
 for i in range(11):base=add(base,neg(y))
ds=[];spec={};sl=Counter();orbitN=Counter()
for d,c in sorted(ss):
 if 60-u@(x@c[:6]==d)>23:continue
 for a in sorted(set(permutations(c))):
  msk=(x@a[:6]==d);l,m=map(int,(60-u@msk,60-v@msk))
  if msk[3]or m>52:continue
  if not l:
   if m:ds.append((d,a,m,neg(sg(msk))));sl[m]+=1
  elif a[3:]==tuple(sorted(a[3:])):
   spec[d,a]=l,m,add(base,sg(msk));orbitN[l,m]+=1
print('orig-unit,second-nonunit',len(ds),sl,'nonorig fixed orbits',len(spec),'budgets',len(orbitN),flush=True)
items=[(s,w(s),w(s^3),Y[s])for s in V]+[(64+j,0,m,z)for j,(_,_,m,z)in enumerate(ds)];assert max(a[0]for a in items)<255
G=defaultdict(list)
for i in items:G[i[1:3]].append(i)
half=[sum((z[r::2]for z in G.values()),[])for r in(0,1)]
Q=[]
for (d,a),(l,m,z)in spec.items():Q.append((23-l,52-m,z,(d,a)))
# Also allow the wholly original-unit case to be tested separately.
oh=[];bb=defaultdict(list)
for a,b,z,i in Q:bb[a,b].append((z,i))
def mult(H,ma,mb):
 C=[[0]*(mb+1)for a in range(ma+1)];C[0][0]=1
 for _,l,m,_ in H:
  for a in range(l,ma+1):
   for b in range(m,mb+1):C[a][b]+=C[a-l][b-m]
 return C
L=mult(half[0],23,52);R=mult(half[1],23,52)
def estimate(a,b):
 visits=0;memory=0
 for i in range(a+1):
  for j in range(b+1):
   u,v=L[i][j],R[a-i][b-j]
   if u*v:visits+=max(u,v);memory=max(memory,min(u,v))
 return visits,memory
for (a,b),Q2 in sorted(bb.items()):
 vis,mem=estimate(a,b)
 oh.append((a,b,vis,mem,len(Q2)))
 if len(sys.argv)>1 and sys.argv[1]=='build'and vis*len(Q2)<=int(sys.argv[2])and mem<=2000000:
  with(p/f'cut-mixed-{a}-{b}.in').open('w')as f:
   print(len(half[0]),len(half[1]),len(Q2),file=f)
   for side in half:
    for s,l,m,z in side:print(s,l,m,*z,file=f)
   for j,(z,i)in enumerate(Q2):print(j,a,b,*z,file=f)
  (p/f'cut-mixed-{a}-{b}-targets.txt').write_text('\n'.join(str(i)for z,i in Q2)+'\n')
(p/'cut-mixed-unit-source.txt').write_text('\n'.join(str((j+64,d,a,m))for j,(d,a,m,z)in enumerate(ds))+'\n')
print('easy/hard per budget, symorbit*estimated hash probes + max stored',[(a,b,v*n,mem,n)for a,b,v,mem,n in sorted(oh,key=lambda t:t[2]*t[4])],flush=True)
print('ALL UNIT',estimate(23,52),flush=True)
