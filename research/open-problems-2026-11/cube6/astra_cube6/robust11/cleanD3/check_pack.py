"""Pure verifier: independently reconstruct the native support of every allowed row from its actual seven coefficients; integer dot products only. Not a claim about the keys absent from the pack."""
from pathlib import Path
from itertools import permutations
from collections import Counter
import sys,numpy as np
p=Path(__file__).resolve().parent;V=[s for s in range(1,128)if s.bit_count()<=3];vi={s:j for j,s in enumerate(V)};lev=np.array([s.bit_count()for s in V]);inc=np.array([[int(s>>i&1)for i in range(7)]for s in V],dtype=np.int64);ray=(p/'rays.txt').read_text().splitlines();W=np.array([list(map(int,l.split()))for l in ray[1:]],dtype='int64');assert int(ray[0])==len(W)and W.shape[1]==63 and np.max(abs(W))<=100000001
f=(p/'all15.in').open();t=int(next(f));a=[]
for i in range(t):
 li=list(map(int,next(f).split()));id,d=li[:2];assert i==id and d==1;n=li[9];r=sorted(set(permutations(li[2:9])));Z=np.asarray((inc@np.array(r,dtype=np.int64).T==1).T,dtype=np.int64);assert len(Z)==n;a.append(Z)
N=int(next(f));K=[]
for l in f:
 ar=list(map(int,l.split()));g,q,m=ar[:3];F=tuple(ar[3:3+m]);u,v,n=ar[3+m:6+m];ns=[0]*6
 for t,n in zip(ar[6+m::2],ar[7+m::2]):ns[t]=n
 K.append((F,q,u,v,tuple(ns)))
assert len(K)==N
R=(p/sys.argv[1]).read_text().splitlines();P={};H={};assigned=set();stats={};C=Counter();perms={};G={};Q={};mn=10**10
for s in R:
 k=s.split()
 if k[0]=='PERM':
  j=int(k[1]);pi=list(map(int,k[2:]));assert sorted(pi)==list(range(7))and j not in P
  P[j]=pi;perms[j]=np.array([vi[sum(1<<pi[i]for i in range(7)if u>>i&1)]for u in V]);continue
 i,r,j,m=map(int,k);assert 0<=i<len(K) and 0<=r<len(W)and j in P and 0<m and i not in assigned;assigned.add(i);F,q,u,v,ns=K[i]
 if F not in G:G[F]=np.array([x.bit_count()*(7-x.bit_count())-sum((x&e).bit_count()==1 for e in F)for x in V],dtype=np.int64)
 if q not in Q:
  perRow=np.array([[a[t][0,lev==l].sum() for t in range(6)]for l in [1,2,3]])
  total=[15*nn-11*int((lev==l).sum())+sum(c*t for c,t in zip(ns,row))+(u.bit_count()==l)+(v.bit_count()==l)for l,nn,row in zip([1,2,3],[2,10,20],perRow)]
  assert total[0]==0;Q[q]=tuple(total[1:])
 if (r,j)not in H:
  y=np.zeros(63,dtype=np.int64);y[perms[j]]=W[r];caps=tuple(int(np.max(Z@y))for Z in a);H[r,j]=(y,caps)
 y,caps=H[r,j];B,C3=Q[q];cost=sum(n*c for n,c in zip(ns,caps));gross=int((11-G[F])@y)-int(y[vi[u]])-int(y[vi[v]]);zz=gross-cost
 for l,M in [(2,B),(3,C3)]:zz+=M*min(int(y[h])for h,s in enumerate(V)if s.bit_count()==l and s not in(u,v))
 assert m==zz>0,(i,r,j,m,zz);C[(r,j)]+=1;mn=min(mn,m)
hard={v[1]for v in K if False};import json;hard={int(k)for k,v in json.loads((p.parent/'p15-shadow-select.json').read_text()).items()if v==['not-yet']};small={i for i,x in enumerate(K)if x[1] in hard};assert len(small)==8938
print('PASS independent actual native sheet capacity: entire roots',len(assigned),'of',N,'hard',len(small&assigned),'of',len(small),'using',len(C),'integer rays relabelled; smallest strict margin',mn)
