"""Compute the unique normalized mixture of unbiased labelled ternary difference rows whose interior response is symmetric. Exploratory unless signs/leftover fitted separately."""
from math import comb
from fractions import Fraction as F
def c(a,b):return comb(a,b)if 0<=b<=a else 0
def p(b,r,j):
 n=2*r+1;return F(sum(c(r+1,x)*c(r,x-1)*c(b-n,j-2*x+1)for x in range(1,r+2)),c(b,j))
def lin(A):
 n=len(A);a=[[F(v)for v in r] for r in A]
 for j in range(n):
  t=next(i for i in range(j,n)if a[i][j]);a[t],a[j]=a[j],a[t];v=a[j][j];a[j]=[t/v for t in a[j]]
  for i in range(n):
   if i!=j and a[i][j]:v=a[i][j];a[i]=[x-v*y for x,y in zip(a[i],a[j])]
 return [z[-1]for z in a]
for b in range(2,36):
 R=list(range((b-1)//2+1));A=[[1]*len(R)+[1]]+[[p(b,r,j)-p(b,r,b-j)for r in R]+[0]for j in range(1,(b-1)//2+1)];x=lin(A);pp=[sum(x[r]*p(b,r,j)for r in R)for j in range(b+1)]
 assert pp[1:-1]==pp[-2:0:-1]
 if b<12:print(b,'x',','.join(map(str,x)),'p',','.join(map(str,pp[1:(b//2+1)])))
print('formal triangular bridge only; mixtures can have negative weights at b>=6')
