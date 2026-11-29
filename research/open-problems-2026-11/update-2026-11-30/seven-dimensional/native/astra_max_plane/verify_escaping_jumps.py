from fractions import Fraction as F
from math import comb
from itertools import combinations_with_replacement as mm,permutations,product
def orig(c,d=1):
 n=len(c);s=[0]*(1<<n);v=[0]*(n+1)
 for x in range(1,1<<n):
  b=x&-x;s[x]=s[x-b]+c[b.bit_length()-1]
  if s[x]==d:v[x.bit_count()]+=1
 return sum(F(v[k],k*comb(n,k)) for k in range(1,n+1))
a=0
for n in range(2,8):
 for c in mm(range(-4,6),n):
  aug=c+(4-sum(c),);R=n*(1-orig(c,2));g=sorted([-x for x in aug if x<0],reverse=True);assert max(aug)-4<=sum(g[:int(R)]);a+=1
print('real half-integral majorization and exact original weights:',a,flush=True)
N=0
for m in range(2,8):
 for v in mm((-6,-3,-1,0,1),m):
  W=set(permutations(v));M=sum(max(0,-x) for x in v)
  for B in [2,4,7,12]:
   h=m//2;Ltot=Ttot=0
   for x in W:
    s=0;T=D=m+1
    for j,y in enumerate(x,1):
     s+=y
     if s==1 and T==m+1:T=j
     if s<=1-B and D==m+1:D=j
    Ttot+=min(m,T);Ltot+=min(T,D,h)
   assert Ttot<=Ltot*(1+F(2*M,B-1)+F(m,h)),(v,B)
   for rest in [(),(-9,),(2,)]:
    c=v+(B,)+rest;n=len(c);e=len(rest)+1
    assert F(Ltot,len(W))<=n*(1-orig(c))*e,(v,B,rest)
   N+=1
print('ordinary order/marked step finite-stop cases:',N,'with three distinct exceptional environments and original cube checks',flush=True)
