'''Independent finite audits for the new multiple-jump case (not a substitute for the asymptotic proof).'''
from itertools import combinations_with_replacement as mm,permutations,combinations,product
from math import comb,factorial
from fractions import Fraction as F
from collections import Counter
def cw(c):
 n=len(c);h=[0]*(1<<n);tot=0
 for s in range(1,1<<n):
  j=s&-s;h[s]=h[s^j]+c[j.bit_length()-1]
  if h[s]==1:k=s.bit_count();tot+=factorial(k-1)*factorial(n-k)
 return F(tot,factorial(n))
def vis(v,D):
 S=set(permutations(v));ct=0
 for ww in S:
  s=0;ct+=1
  for x in ww:
   s+=x
   if s<0:break
   if s<=D:ct+=1
 return F(ct,len(S))
def port_bound(v,D):
 m=len(v);a=[x for x in v if x>0];z=F(1)
 for l in range(1,len(a)+1):
  for aa in combinations(a,l):
   c=[1]+[0]*D
   for x in aa:c=[sum(c[max(0,j-x):j+1]) for j in range(D+1)]
   z+=F(sum(c),comb(m,l))
 return z
V=W=0
for m in range(1,8):
 for v in mm((-1,1,2,4),m):
  for d in [0,1,2,3,5,8]:
   assert vis(v,d)<=port_bound(v,d),(v,d);V+=1
for q in range(1,5):
 for neg in mm((-1,-2,-4),q):
  for e in range(1,4):
   for b in mm((2,3,4),e):
    p=2-sum(neg)-sum(b)
    if not 1<=p or p+q+e>9:continue
    c=(1,)*p+neg+b[:-1];d=sum(b);w=cw(c)
    lo=(1,)*(p+e-1)+neg;baseline=1-cw(lo)
    v=(-1,)*(p+e-2)+tuple(-a for a in neg)
    upper=baseline+(len(b)-1)*(vis(v,d) if len(b)>1 else F(0))/(len(c))
    assert 1-w<=upper,(q,p,b,neg,w,upper);W+=1
print('direct complete ordinary-prefix occupancy/positive forest relaxation',V,'; actual multi-jump failures vs baseline + marked bands:',W,flush=True)
T=0
for m in range(2,8):
 for c in mm((-5,-2,-1,1),m):
  for B in (2,4,7):
   h=m//2;v=[max(-2,x) for x in c];mu=F(sum(v),m);vv=sum((x-mu)**2 for x in v)/m
   cnt=0;em=ez2=el=0
   for x in set(permutations(c)):
    s=sf=L=0
    for k,y in enumerate(x,1):
     s+=y;sf+=max(-2,y);L=k
     if s==1 or s<=1-B or k==h:break
    z=sf-mu*L;em+=z/(m-L);ez2+=z*z;el+=L;cnt+=1
   assert em==0 and ez2<=8*vv*el,(c,B,em,ez2,el);T+=1
print('predictable-stop exact normalized martingale & stopped quadratic-variation cases:',T,flush=True)
