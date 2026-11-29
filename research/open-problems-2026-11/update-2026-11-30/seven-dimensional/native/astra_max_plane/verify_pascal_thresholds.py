"""Independent rational arithmetic: explicit sparse Vandermonde nullvector vs closed mean;
inductive threshold table and symbolic-binomial lower envelope."""
from fractions import Fraction as F
from math import prod,comb
def explicit(t,u):
 E=list(range(0,2*u,2))+list(range(1,2*t,2));k=len(E)-1
 cs=[F((-1)**e,prod(e-z for z in E if z!=e)) for e in E]
 for d in range(k):assert sum(((-1)**e)*x*e**d for e,x in zip(E,cs))==0
 return sum(e*x for e,x in zip(E,cs))/sum(cs)
def mean(t,u):return F((2*t-1)*(u-1),t+u-2)
for t in range(1,10):
 for u in range(max(2,t),13):assert explicit(t,u)==mean(t,u)
# More efficient first two full-scale direct tests: barycentric vector without high moments
for t,u in [(20,40),(40,60),(60,79),(60,100),(100,139),(160,239)]:
 E=list(range(0,2*u,2))+list(range(1,2*t,2));cs=[F((-1)**e,prod(e-z for z in E if z!=e)) for e in E]
 assert sum(e*x for e,x in zip(E,cs))/sum(cs)==mean(t,u)
T={1:20,2:40,3:60,4:79}
for n in (5,6,7):
 U={}
 for r,t in T.items():
  if r+1 not in T:continue
  u=T[r+1];k=t+u-1;m=mean(t,u);q=F(2*k-r,n+1);U[r]=k+int(q!=m)
  print(n,r,k,m,q,U[r])
 T=U
delta=(0,5,11,17,22,9)
def B(r):return 14*r+1+(delta[r] if r<len(delta) else 0)
def tab(n):
 m=n-4;v=sum(comb(m,i)*B(i+1) for i in range(m+1));w=(7*n-13)*2**m+sum(x*(comb(m,i) if i<=m else 0) for i,x in enumerate(delta[1:]));assert v==w;return v
print('first-saving all-dimension lower bound, n=4..15:',[tab(n) for n in range(4,16)])
print('PASS',flush=True)
