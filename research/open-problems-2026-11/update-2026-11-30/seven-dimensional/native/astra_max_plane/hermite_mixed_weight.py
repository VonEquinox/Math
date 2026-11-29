"""Direct numerical projective S5/Hermite formulation. Modular consistency alone is not a proof."""
from itertools import product
from math import comb
import sys,numpy as np,sympy as s
def weighted(weights,cap):
 if not weights:yield ();return
 for i in range(cap//weights[0]+1):
  for p in weighted(weights[1:],cap-i*weights[0]):yield(i,)+p
def gauss(A,p):
 A=A.copy().astype(np.int64);n,m=A.shape;r=0
 for j in range(m):
  i=np.flatnonzero(A[r:,j])
  if not len(i):continue
  z=r+int(i[0]);A[[r,z]]=A[[z,r]]
  t=pow(int(A[r,j]),-1,p);A[r]=A[r]*t%p;A[r+1:]=(A[r+1:]-A[r+1:,j,None]*A[r])%p;r+=1
  if r==n:break
 return r
def run(k,bneed,D,p=127):
 v=s.symbols('c2:6');t=s.symbols('t');H=t**5-t**4+sum(a*t**(3-i)for i,a in enumerate(v));alpha=s.Rational(1,3)
 A=[s.expand(H.diff(t,4-i).subs(t,alpha)/s.factorial(4-i))for i in range(1,5)]
 B=[H.subs(t,1),H.diff(t).subs(t,1),H.diff(t,2).subs(t,1)/2,H.subs(t,-1)]
 y=s.symbols('b:4'); sol=s.solve([b-z for b,z in zip(B,y)],v,dict=True)[0]
 def mod(x):
  x=s.Rational(x);return int(x.p)*pow(int(x.q),-1,p)%p
 cc=[[mod(s.expand(a.subs(sol)).coeff(b))for b in y]+[mod(a.subs(sol).subs(dict.fromkeys(y,0)))]for a in A]
 whiteproj={v[i]:(-1)**(i+2)*comb(5,i+2)*s.Rational(1,5)**(i+2) for i in range(4)}
 wa=[mod(a.subs(whiteproj)) for a in A]
 beta=list(weighted([3,2,1,2],bneed-1)); bi={b:i for i,b in enumerate(beta)}; r=len(beta)
 move=[]
 for j in range(4):
  old=[];new=[]
  for i,b in enumerate(beta):
   z=list(b);z[j]+=1;z=tuple(z)
   if z in bi:old.append(i);new.append(bi[z])
  move.append((np.array(old),np.array(new)))
 def mult(f,j):
  a=f*cc[j][-1]
  for i,(u,vv) in enumerate(move):a[vv]+=f[u]*cc[j][i]
  return a%p
 n=sum(1 for x in weighted([2,3,4,5],D) if sum((i+1)*z for i,z in enumerate(x))>=k)
 M=np.empty((r,n),dtype=np.uint8);start=np.zeros(r,dtype=np.int32);start[bi[(0,0,0,0)]]=1; pos=0
 def dfs(j,fac,ordA,cost,av):
  nonlocal pos
  if j==4:
   if ordA>=k:M[:,pos]=fac;pos+=1
   return
  while cost<=D:
   dfs(j+1,fac,ordA,cost,av);cost+=2+j;ordA+=1+j;av=av*wa[j]%p;fac=mult(fac,j)
 dfs(0,start,0,0,1);assert pos==n
 from four_catalan_third import compact_full
 print('A,B,D',k,bneed,D,'matrix',M.shape,flush=True)
 ok,piv=compact_full(M,p);print('full minor',ok,piv,flush=True)
if __name__=='__main__':
 import sys
 if len(sys.argv)>1:run(*map(int,sys.argv[1:]))
 else:
  for gap in (7,5):
   for target in range(39,30,-1):
    a=target-2*gap;b=target-3*gap;d=a+b-2
    if b>=16:run(a,b,d)
