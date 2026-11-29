from itertools import combinations,product
from math import comb,gcd
from fractions import Fraction
def allsizes(n,r):
 g=gcd(n,r);c=comb(n-2,r-1);ans=[(c,'pair')]
 for m in range(n//g,n,n//g):
  p=m*r//n;a,b=divmod((m-p)*(r-p)*comb(m,p)*comb(n-m,r-p),n);assert not b and a==sum((j-p)*comb(m,j)*comb(n-m,r-j)for j in range(p+1,r+1))
  ans.append((a,m))
 return ans
for n in range(5,21):
 for r in range(2,(n-1)//2+1):
  A=allsizes(n,r);q=min(z for z,_ in A)
  if q<=8:print('n,r',n,r,'minimum',q,'all minimizing signatures',[t for z,t in A if z==q])
  if n>10:continue
  S=list(combinations(range(n),r));h=gcd(n,r)
  # Difference at most 3 and all fractional classes, quotient permutation symmetry exactly.
  for a in range(n+1):
   for b in range(n+1-a):
    for c in range(n+1-a-b):
     d=n-a-b-c
     if not a or a==n:continue
     raw=[0]*a+[1]*b+[2]*c+[3]*d;A0=sum(raw)
     if A0*r%n:continue
     vals=[sum(raw[i]for i in U)-A0*r//n for U in S];z=sum(max(x,0)for x in vals);assert z>=q
     if z==q:assert (a==n-sum(t>0 for t in raw) and b==n-a and (q,n-a) in A) or (a==1 and b==n-2 and c==1 and (q,'pair')in A)
print('PASS exact boundary sum; all n<=10 feasible integer difference-types of span up to 3, including all nonprimitive fractional coefficient classes.')
