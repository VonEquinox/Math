"""Tiny independent integer sanity checks for nine-dimensional real triple cover obstruction."""
from itertools import combinations_with_replacement as cw, combinations,permutations
from fractions import Fraction as F
from math import gcd
def rank(a):
 R=[list(map(F,r))for r in a];n=0
 for j in range(5):
  z=next((u for u in range(n,len(R))if R[u][j]),None)
  if z is None:continue
  R[z],R[n]=R[n],R[z];d=R[n][j];R[n]=[x/d for x in R[n]]
  for i in range(n+1,len(R)):
   t=R[i][j]
   if t:R[i]=[x-t*y for x,y in zip(R[i],R[n])]
  n+=1
 return n
T=(-1,0,0,0,0);D=(F(-1,2),)*3+(0,F(1,2));C=(F(-1,3),)*4+(F(1,3),)
out=set()
for d in range(1,7):
 for a in cw(range(-d,d+1),5):
  if sum(a)!=-d or sum(i*i for i in a)>d*d:continue
  M=[[(s>>j)&1 for j in range(5)] for s in range(1,32) if sum(a[j]for j in range(5)if(s>>j)&1)%d==0]
  if rank(M)==5:out.add(tuple(F(x,d)for x in a))
assert out=={T,D,C};print('PASS only three determined 5-tail rows:',sorted(out))
# In all-heavy all-3-one data, check additional columns from those row types, with norm obstructions.
def vp(t,p):
 n=0
 while t%p==0:t//=p;n+=1
 return n
def poss(x):
 if not x:return True
 return (vp(x.numerator,2)-vp(x.denominator,2))%2==1 and (vp(x.numerator,5)-vp(x.denominator,5))%2==0
keep=set();kill={}
for a in cw(sorted(set(T+D+C)),5):
 if sum(a)!=-1:continue
 beta=1-sum(x*x for x in a)
 if beta<0:continue
 n2=sum(x.denominator==2 for x in a);n3=sum(x.denominator==3 for x in a)
 if poss(F(beta)):keep.add((n2,n3))
 else:kill[n2,n3]=beta
assert keep=={(0,0),(0,3),(2,0),(2,3),(4,0)};print('PASS heavy column allowed half/third counts:',sorted(keep),'excluded via rational norm:',kill)
U=set(permutations((-3,-3,-3,3,6,6,6)));assert len(U)==140
for v,n in [((-3,-3,-3,0,3,6,6),6),((-2,-2,-2,-2,2,6,6),12)]:
 V=[a for a in U if sum(x*y for x,y in zip(v,a))==0];ok=sum(sum(x*y for x,y in zip(a,b))==0 for a,b in combinations(V,2));assert len(V)==n and not ok
 print('PASS common D0 pool',len(V),'orthogonal pairs',ok)
