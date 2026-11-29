from fractions import Fraction as Q
from math import factorial
from itertools import combinations_with_replacement,combinations
from collections import Counter
from functools import cache
@cache
def primitive(d):
 # normalized difference, computed from original integer augmented normals
 ans=[Q(0)]*(1<<(d+1));old=Q(d-1,d**(d-1));inc=Q(1,d**(d-1))
 for l,k in [(d-2,-old),(d-1,inc)]:
  for v in combinations_with_replacement(range(d),l):
   dt=Counter(v);m=factorial(l)
   for num in dt.values():m//=factorial(num)
   normal=[1-dt[i]for i in range(d)]+[2-d+l]
   assert all(t<=1 for t in normal)and sum(normal)==2
   for mask in range(1<<(d+1)):
    if sum(t for i,t in enumerate(normal)if(mask>>i)&1)==1:ans[mask]+=m*k
 return ans
for n in range(2,8):
 N=n+1
 for s in range(1,N//2+1):
  B=tuple(range(s,N));b=len(B);z=[Q(0)]*(1<<N);net=0
  for r in range(s):
   for t in combinations(range(1,s),r):
    labels=B+t+(0,);h=primitive(b+r);scale=(-1)**r;net+=Q(scale,b+r)
    for mask in range(1<<N):
     m=sum((1<<i)for i,w in enumerate(labels)if mask>>w&1);z[mask]+=scale*h[m]
  a=(1<<s)-1;assert z==[int(i==a or i==((1<<N)-1)^a)for i in range(1<<N)]
  assert net==Q(factorial(s-1)*factorial(b-1),factorial(n))
  print('PASS original delta all signed projective representatives and true rows n,s=',n,s,'net=',net,flush=True)
