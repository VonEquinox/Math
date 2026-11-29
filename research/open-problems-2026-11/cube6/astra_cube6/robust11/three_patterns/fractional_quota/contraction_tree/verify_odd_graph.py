from pathlib import Path
from itertools import combinations,product
from math import comb
from fractions import Fraction as F
import numpy as np
p=Path(__file__).resolve().parent;k=p.parents[1]/'small_pair_table/height_spectrum';C=list(combinations(range(7),3));E=list(combinations(range(7),2));B=[set(c)for c in C];hits=lambda c,v:sum(c[i]for i in v)==1
def direct(c,U):
 v=[sum(c[i]for i in U)]+[c[i]for i in range(7)if i not in U];return 60-sum(60//(t*comb(4,t)) for t in range(1,5)for x in combinations(range(4),t)if hits(v,x))
def ell(c,U):
 d=sum(c[i]for i in U);outside=[c[i]for i in range(7)if i not in U];pi=outside.count(1);m=sum(t<0 for t in outside)
 return 0 if d<=1 else 60//(pi+1) if d==2 else int(F(60*(pi+m+1),(pi+1)*(pi+2)))
def gen(c,r):
 if len(c)==6:yield c+(1-r,);return
 for l in range(r+1):yield from gen(c+(1-l,),r-l)
C0=list(gen((),5));assert len(C0)==462
for c in C0:
 for s in B:assert direct(c,s)==ell(c,s)
for h in(3,5):
 R=[tuple(map(int,l.split()))[1:]for l in(k/f'h{h}.txt').read_text().splitlines()[1:]]
 assert all(sum(hits(c,(i,))for c in R)==13 for i in range(7));q={0,1};T=[sum(hits(c,U)for c in R)-13 for U in B];P=[sum(hits(c,e)for c in R)-(h if set(e)==q else 13)for e in E];L=[sum(ell(c,U)for c in R)for U in B]
 b=[59+(13-h)*U.isdisjoint(q)-sum(v for e,v in zip(E,P)if U.isdisjoint(e))-w//5 for U,w in zip(B,L)];assert all(w%5==0 for w in L)
 assert b==[3*T[i]+sum(x for V,x in zip(B,T)if U.isdisjoint(V))for i,U in enumerate(B)]
 d=[sum(x for U,x in zip(B,T)if i in U)for i in range(7)];s=sum(T);cop={e:(sum(x for A,x in zip(B,b)if set(e)<=A)-2*s+2*(d[e[0]]+d[e[1]]))//5 for e in E};back=[(v-s+sum(d[i]for i in U)-sum(cop[e]for e in combinations(sorted(U),2)))//2 for v,U in zip(b,B)];assert back==T
print('PASS all 462 x 35 unit/three-block prices, and direct complete inverse on native 13-cover plugged h=3 and5')
for r in(2,3,4,5):
 n=2*r+1;s=list(map(set,combinations(range(n),r)));A=np.array([[r*int(i==j)+int(x.isdisjoint(y))for j,y in enumerate(s)]for i,x in enumerate(s)],dtype=np.int64);h=A.shape[0];x=0;P=1009
 for j in range(h):
  nz=np.flatnonzero(A[x:,j]%P)
  if not len(nz):continue
  l=x+int(nz[0]);A[[x,l]]=A[[l,x]];A[x]=A[x]*pow(int(A[x,j]),-1,P)%P;A[x+1:]=(A[x+1:]-A[x+1:,j:j+1]*A[x])%P;x+=1
 assert h-x==n-1
 print('r',r,'matrix size',h,'native mod1009 nullity',h-x,'first ambiguity mass',comb(2*r-1,r-1))
for r in(2,3):
 n=2*r+1;s=list(combinations(range(n),r));T=comb(n-2,r-1);cnt=0
 for u in product(range(-2,3),repeat=n):
  if sum(u)or not any(u):continue
  x=[sum(u[j]for j in v)for v in s];w=sum(max(z,0)for z in x);assert w>=T
  if w==T:assert tuple(sorted(u))==(-1,)+(0,)*(n-2)+(1,);cnt+=1
 assert cnt==n*(n-1)
print('PASS all short integer kernel candidates over [-2,2] at r=2,3 have the sharp mass and only the classified minimum differences')
