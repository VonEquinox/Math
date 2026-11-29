"""One-chart boundary-lattice chart: solve all integrality conditions of its true boundary rows modulo 4,3,5. Every positive certificate is multiplied out in original 128 cuts. Random choice of giving columns is heuristic, never an impossibility."""
from itertools import combinations,combinations_with_replacement
from pathlib import Path
from math import gcd,lcm,comb
from functools import reduce
from fractions import Fraction as F
import numpy as np,sys,json,time,random
from collections import Counter
p=Path(__file__).resolve().parent;V=frozenset(range(7));anchor=2;X=sorted(V-{anchor});I=[frozenset(x)for n in range(1,7)for x in combinations(X,n)]
B=[tuple(2-len(s)if i==anchor else int(i in s)for i in range(7))for s in I];extra={(0,1):3,(0,4):2,(1,4):2,(3,4):2}
rows=sorted({tuple(1-u.count(i)for i in range(7)) for u in combinations_with_replacement(range(7),5)}-set(B));D=np.array([26+extra.get(tuple(sorted(s if len(s)<=3 else V-s)),0)for s in I],dtype='int64')
A=lambda rr:np.array([[sum(r[i]for i in u)==1 for r in rr]for u in I],dtype='int64')
M=np.array([[((-1)**(len(t&s)+1))*(60//(len(t|s)*comb(6,len(t|s))))for s in I]for t in I],dtype='int64')
AB=A(B);AC=A(rows);assert np.all(AB@M==60*np.eye(63,dtype='int64'))
C=M@AC;u=M@D;assert np.min(u)==2 and np.all(u>0);assert np.all(AB@C==60*AC);ordj=np.array([60//reduce(gcd,col,60)for col in C.T],dtype='int64');print('native nonchart row orders',Counter(ordj),'target2 mod chart order',60//reduce(gcd,u,60),flush=True)
def lin(A,b,q,prime,rng):
 a=np.column_stack([A%q,b%q]);nr,n=a.shape;n-=1;K=rng.permutation(n);a[:,:n]=a[:,K];r=0;pp=[]
 for i in range(n):
  ix=np.flatnonzero(a[r:,i]%prime)
  if not len(ix):continue
  t=r+ix[0];a[[r,t]]=a[[t,r]];a[r]=(a[r]*pow(int(a[r,i]),-1,q))%q
  col=a[:,i].copy();col[r]=0;a=(a-col[:,None]*a[r])%q;pp.append(i);r+=1
  if r==nr:break
 f=[i for i in range(n)if i not in pp];z=np.zeros(n,dtype='int64')
 if r<nr:
  if np.any(a[r:,-1]%prime):return
  if q>prime:
   t=lin(a[r:,f]//prime,a[r:,-1]//prime,q//prime,prime,rng)
   if t is None:return
   z[f]=t
 z[pp]=(a[:r,-1]-a[:r,:n]@z)%q;tmp=z.copy();z[K]=tmp;assert np.all((A@z-b)%q==0);return z
def npcast(x):return list(map(int,x))
def certify(d,y,z):
 sol=[(r,int(w))for r,w in zip(B+rows,list(y)+list(z))if w];assert min(w for r,w in sol)>0 and sum(w for r,w in sol)==32*d
 for s in range(128):
  a=frozenset(i for i in V if s>>i&1);a=a if len(a)<=3 else V-a
  t=(d//2)*(26+extra.get(tuple(sorted(a)),0))if a else 0
  assert sum(v for r,v in sol if sum(r[i]for i in range(7)if s>>i&1)==1)==t
 f=p/f'h5-endpoint-scale{d}-modular.json'
 if not f.exists():f.write_text(json.dumps({'scale':d,'rows':sol},separators=(',',':')))
rng=np.random.default_rng(771342);start=time.monotonic();best={};st=Counter();extraSc=[6,10,12,20,24,30,40,60,8,4,16,18,36,48,72,84,96,108,2]
for ii in range(int(sys.argv[1])if len(sys.argv)>1 else 4000):
 d=extraSc[ii%len(extraSc)] if ii<len(extraSc)*8 else 2*int(rng.integers(1,61));m=d//2
 if d==120:continue
 target=m*u;order=60//reduce(gcd,target,60);levels=sorted(set(int(t)for t in ordj));h=ii//len(extraSc)
 if h%4==0:sel=np.flatnonzero(np.gcd(order,ordj)==ordj)
 elif h%4==1:sel=np.flatnonzero(np.gcd(order,ordj)>1)
 elif h%4==2:sel=np.flatnonzero(ordj<=max(order,5))
 else:sel=np.arange(len(rows))
 zs=[]
 for mod,prime in [(4,2),(3,3),(5,5)]:
  if not np.any(target%mod):zs.append(np.zeros(len(sel),dtype='int64'));continue
  zz=lin(C[:,sel],target,mod,prime,rng)
  if zz is None:break
  zs.append(zz)
 if len(zs)!=3:continue
 n=np.zeros(len(rows),dtype='int64');n[sel]=(45*zs[0]+40*zs[1]+36*zs[2])%ordj[sel];v=target-C@n;assert not np.any(v%60);v//=60
 q=max(0,max((-v+u-1)//u));dd=d+120*q;dq=int(dd)
 if dq<best.get(d,10**7):
  best[d]=dq;certify(dq,v+q*u,n);print('PASS true integer original scale',dq,'residue',d,'sheets',32*dq,'outside-chart',int(n.sum()),'negative bound repaired with',q,'full binary periods',flush=True)
 if ii%2500==2499:print('status',ii,best,flush=True)
 if len(best)==59 and max(best.values())<10000:
  print('PASS all even residue classes with certified bound',max(best.values()),'earliest provable conductor from this run',max(best.values())-118,flush=True);break
