'''Partial extension to all rank-three quotients on five nonzero projective lines, with arbitrary real moduli; enumerate exact realizable oriented-matroid types and positive circuits.'''
from itertools import combinations,product,permutations
from collections import Counter
from verify_low6_types import wg,circuits
from math import prod
from pathlib import Path
import sys
TYPES={
 'u':[(1,i,i*i)for i in range(5)],
 'l':[(i,1,0)for i in range(3)]+[(0,0,1),(1,0,1)],
 'p':[(1,0,0),(0,1,0),(1,1,0),(0,0,1),(1,0,1)],
 'f':[(i,1,0)for i in range(4)]+[(0,0,1)]}
def det(a,b,c):return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])
def autom(C):
 S=set(C);G=[]
 for r in permutations(range(5)):
  for f in product(range(2),repeat=5):
   pi=tuple(2*r[j//2]+(j%2^f[j//2])for j in range(10))
   if all(tuple(sorted(pi[i]for i in c))in S for c in S):G.append(pi)
 return G
def gen(o):
 raw={n:[]for n in (30,32)};D=TYPES[o];B=[v for w in D for v in(w,tuple(-x for x in w))];C0=circuits(B);G=autom(C0);R=[tuple(D[i]for i in k)for k in combinations(range(5),3)if not det(*(D[i]for i in k))];seen=set();mx=0
 for z in (0,1):
  for m in wg(11-z,10):
   m=tuple(m)
   if any(m[i]+m[i+1]==0 for i in range(0,10,2))or (z,m)in seen:continue
   orb={(z,tuple(m[i]for i in p))for p in G};seen.update(orb);m=min(orb)[1]
   K=[c for c in C0 if all(m[i]for i in c)];used=set().union(*map(set,K))if K else set()
   if any(m[i]and i not in used for i in range(10)):continue
   N=z+sum(prod(m[i]for i in c)for c in K);mx=max(mx,N)
   if N<30:continue
   gg=[];ix=z;C=[1<<i for i in range(z)];d=[-1]*z
   for j,t in enumerate(m):gg.append(tuple(range(ix,ix+t)));ix+=t;d.extend([j//2]*t)
   for c in K:C.extend(sum(1<<i for i in t)for t in product(*(gg[j]for j in c)))
   assert N==len(set(C));C=sorted(C,key=lambda x:(x.bit_count(),x))
   if any(sum(bool(c&(1<<i|1<<j))for c in C)<4 for i,j in combinations(range(11),2)):continue
   nm='five6'+o+str(z)+'_'+''.join(chr(97+t)for t in m);pp=[(i,j)for a in gg for i,j in combinations(a,2)];idx={c:u for u,c in enumerate(C)}
   def perm(ii):return [idx[sum(1<<ii[i] for i in range(11)if c>>i&1)]for c in C]
   gg0=[]
   for i,j in pp:
    arr=list(range(11));arr[i],arr[j]=j,i;gg0.append(perm(arr))
   for a in G:
    if all(a[i]==i for i in range(10))or tuple(m[i]for i in a)!=m:continue
    arr=list(range(11))
    for j in range(10):
     for ix,iy in zip(gg[j],gg[a[j]]):arr[ix]=iy
    gg0.append(perm(arr))
   rr=[]
   for word in range(32):
    t=[i for i in range(5)if word>>i&1]
    rr.append(3 if any(det(*(D[i]for i in x)) for x in combinations(t,3))else min(2,len(t)))
   assert len(gg0)>=len(pp)
   for n in raw:
    if N>=n:raw[n].append((N,nm,C,gg0,pp,d,rr))
 print(o,'degenerate triples',R,'signed aut',len(G),'max all-circuit count',mx,flush=True)
 for n,W in raw.items():
  print(o,n,'surviving',len(W),'by N',dict(sorted(Counter(i[0]for i in W).items())),flush=True)
  t=Path(f'/tmp/ico_gall{n}.dat').read_text().splitlines();h=3+int(t[2])
  with open(f'/tmp/ico_five6{o}{n}.dat','w')as f:
   f.write('\n'.join(t[:h])+'\n'+str(len(W))+'\n')
   for N,nm,C,gg0,p,d,rr in sorted(W):
    print(nm,N,*C,len(gg0),file=f)
    for g in gg0:print(*g,file=f)
    print(len(p),*(i for c in p for i in c),file=f);print(*d,*rr,file=f)
if __name__=='__main__': 
 for o in (sys.argv[1:]or list(TYPES)):gen(o)
