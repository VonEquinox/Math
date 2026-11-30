"""One free single-kernel ray x(t) and a fully external ray y. Complete
rational linear sweep of 13 possible root/free-spanned planes for y."""
from itertools import combinations,product
from fractions import Fraction as F
from math import gcd,lcm
from pathlib import Path
import tempfile,subprocess
P=Path(__file__).resolve().parent
def det(a,b,c):return dot(cr(a,b),c)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cr(a,b):return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2]for i in range(3))
def sg(x):return (x>0)-(x<0)
def add(*l):return tuple(map(sum,zip(*l)))
def as_int(a):
 d=lcm(*(F(x).denominator for x in a));b=tuple(int(x*d)for x in a);g=gcd(*b)
 return tuple(x//g for x in b)if g else b
def zz(i,t):
 x=[0]*4;j,k,l=[u for u in range(4)if u!=i];x[j],x[k],x[l]=1,t,-1-t;return tuple(x[:3])
root=[]
for i,j in combinations(range(4),2):
 a=[0]*4;a[i]=1;a[j]=-1;root.append(tuple(a[:3]))
Q0=[(1,0,0),(0,1,0),(0,0,1),(1,1,1),(1,1,0),(1,0,1),(0,1,1)]
def canonQ(v):
 x=as_int(v);z=next((a for a in x if a),0)
 return x if z>=0 else tuple(-h for h in x)
for a,b in combinations(root,2):
 assert not any(cr(a,b))or canonQ(cr(a,b))in Q0
def cells(x):
 M=Q0+[canonQ(cr(r,x))for r in root]
 M=list(dict.fromkeys(M))
 E={}
 for g,h in combinations(M,2):
  q=canonQ(cr(g,h))
  if not any(q):continue
  for s in (1,-1):
   y=tuple(s*a for a in q);p=n=0
   for i,z in enumerate(M):
    c=dot(y,z)
    if c>0:p|=1<<i
    elif c<0:n|=1<<i
   E.setdefault((p,n),y)
 T=list(E.items());V={}
 def check(p,n,S):
  if (p|n)&15==15:V.setdefault((p,n),add(*S))
 for k,((p,n),x0)in enumerate(T):
  check(p,n,[x0])
  for l in range(k+1,len(T)):
   ((q,r),y)=T[l]
   if p&r or n&q:continue
   u,v=p|q,n|r;check(u,v,[x0,y])
   for j in range(l+1,len(T)):
    ((a,b),w)=T[j]
    if u&b or v&a:continue
    check(u|a,v|b,[x0,y,w])
 return V
def mid(R):
 Q=sorted(R)
 return [Q[0]-1,Q[-1]+1,*Q,*[(a+b)/2 for a,b in zip(Q,Q[1:])]]
E={}
for k in range(4):
 x0,x1=zz(k,F(0)),zz(k,F(1));T={F(0),F(-1)}
 for r in root:
  for a,b in combinations(Q0,2):
   A=det(a,b,cr(r,x0));B=det(a,b,cr(r,x1))-A
   if B:T.add(-A/B)
 V={}
 for t in mid(T):
  if t in (0,-1):continue
  x=as_int(zz(k,t))
  # No extra critical roots from determinants of two varying normal vectors:
  # their cross is proportional to x * det(r,s,x).
  for y in cells(x).values():
   assert all(dot(y,v) for v in Q0[:4]);y=as_int(y)
   for s in (-1,1):
    q=tuple(a*s for a in x);D=root+[q,y]
    key=tuple(sg(det(*u))for u in combinations(D,3))
    V.setdefault(key,(*q,*y))
 print('single kernel',k,'critical angular coords',sorted(T),'allowed sign panels',len(V),flush=True)
 E.update(V)
print('complete non-root external pairs',len(E),flush=True)
with tempfile.TemporaryDirectory(prefix='ico_eight_root_sweep_')as d:
 q=Path(d)/'go';subprocess.run(['g++','-O3','-std=c++17',P/'t10_s3_four_singleton_8root_external.cpp','-o',q],check=True)
 with(P/'t10_s3_four_singleton_8root_external_candidates.dat').open('w')as f:
  subprocess.run([q],input='\n'.join(' '.join(map(str,a))for a in E.values())+'\n',text=True,stdout=f,check=True)
 for l in(P/'t10_s3_four_singleton_8root_external_candidates.dat').open():
  if not l.startswith('C '):print(l.strip(),flush=True)
