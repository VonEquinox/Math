from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement as mm,permutations,product
from math import comb,factorial,prod
def cube(a,p):
 n=p+len(a);w=F(0)
 for z in range(1<<len(a)):
  u=1+sum(v for i,v in enumerate(a) if z>>i&1);j=u+z.bit_count()
  if u<=p:w+=F(comb(p,u),j*comb(n,j))
 return n*(1-w)
def law(a,p):
 q=len(a);n=p+q;d=sum(a)-p;v=[F(0)]*(q+1)
 for l in range(1,q+1):
  for ix in combinations(range(q),l):
   aa=[a[i] for i in ix];s=sum(aa);c=[1]+[0]*d
   for x in aa:c=[sum(c[max(0,j-x):j+1]) for j in range(d+1)]
   v[l]+=F(factorial(l-1)*factorial(n-l-1),factorial(n-1))*max(s-d,0)*c[d]
 return v
def independent_ports(a,p):
 q=len(a);n=p+q;d=sum(a)-p;v=[F(0)]*(q+1)
 for l in range(1,q+1):
  w=0
  for ix in permutations(range(q),l):
   for rr in product(*(range(a[i]+1) for i in ix)):
    if sum(rr[:-1])<=d<sum(rr):w+=1
  v[l]=F(w*factorial(n-l-1),factorial(n-1))
 return v
T=S=0
for q in range(1,6):
 for a in mm(range(1,6),q):
  for p in range(1,sum(a)+1):
   v=law(a,p);assert sum(v)==1 and sum(k*m for k,m in enumerate(v))==cube(a,p),(a,p,v);T+=1
   if q<=3 and max(a)<=4:assert v==independent_ports(a,p);S+=1
print('exact independent cube/forest/normalization',T,'; explicitly ordered distinct ports',S)
