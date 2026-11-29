"""Checks raw strict-record reversal and the exact harmonic/optimal-control sparse-tail certificate."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import factorial
from collections import Counter
@cache
def phi(g,h):
    return 2+F(3*h,g+1)+F(h*(h-1),(g+1)*(g+2))
@cache
def opt(g,h,k):
    if not g:return F(0)
    a=F(g,g+h);x=F(h,g+h)*opt(g,h-1,0) if h else 0
    if k==2:return x
    if k==1:return x+a*(1+opt(g-1,h,2))
    return x+a*max(opt(g-1,h,0),1+opt(g-1,h,1))
ng=0
for h in range(24):
 for g in range(1,44):
    r=F(g,g+h)*phi(g-1,h)
    if h:r+=F(h,g+h)*phi(g,h-1)
    assert r==phi(g,h)
    if g>=2:assert F(g*(g-1),(g+h)*(g+h-1))*phi(g-2,h)==1+F(g,g+h)
    assert opt(g,h,0)<=phi(g,h),(g,h)
    ng+=1
print('independent all-remainder dynamic control, harmonic equations and forced GG payment',ng,flush=True)
def weight(c):
 n=len(c);dp=[Counter() for _ in range(n+1)];dp[0][0]=1
 for i,x in enumerate(c):
  for j in range(i,-1,-1):
   for h,z in dp[j].items():dp[j+1][h+x]+=z
 return sum((F(factorial(k-1)*factorial(n-k)*dp[k][2],factorial(n)) for k in range(1,n+1)),F(0))
raw=0
for n in range(1,12):
 for c in combinations_with_replacement((-12,-5,-2,2,3,8),n):
  p=c.count(2);b=sum(x%2 or x>=4 for x in c);q=sum(not x%2 and x< -2*p for x in c);w=weight(c);r=n*(1-w)
  d=sum((F(1,2) if x%2 else F(x>=4) for x in c),F(0))
  assert q<=r+b*phi(q,max(0,b-1)) and q<=r+3*b and q<=r+d*(phi(q,max(0,b-1))-1) and q<=4*r,(c,q,r,b,d)
  raw+=1
print('original rational grouped hyperplanes vs both sharp-form giant count certificates',raw,flush=True)
profiles=[(-6,-6,-3,1,2,4),(-6,-6,-2,2,5,8),(-8,-8,-2,1,2,8,9),(-8,-8,-8,2,3,8,16),(-8,-8,-8,-5,2,4,8),(-6,-6,1,1,2,4)]
maps=0
for c in profiles:
 n=len(c);p=c.count(2);G={i for i,x in enumerate(c) if not x%2 and x< -2*p};X={i for i,x in enumerate(c) if x%2 or x>=4}
 for order in permutations(range(n)):
  if order[0] not in G:continue
  h=top=0;rec=None
  for k,i in enumerate(order):
   h+=c[i]
   if h==2 and h>top:rec=k;break
   top=max(top,h)
  if rec is None:continue
  k=max(k for k in range(rec+1) if order[k] in X);j=order[k];rs=order[:k][::-1];a=2-2*p-c[j];h=0
  assert rs[-1] in G and 0>a-2
  for u in rs:
   h+=c[u];assert h>a-2
  assert a<=h<=a+2*p
  maps+=1
print('labelled genuine giant-first strict record histories reversed at last exceptional mark',maps,flush=True)
maps=0
for c in profiles:
 n=len(c);p=c.count(2);G={i for i,x in enumerate(c) if not x%2 and x< -2*p};X={i for i,x in enumerate(c) if x%2 or x>=4}
 for order in permutations(range(n)):
  if order[0] not in G:continue
  h=0;rec=None;res={0}
  for k,i in enumerate(order):
   res.add(h%2);h+=c[i]
   if h>0 and not h%2:
    if h==2:rec=k
    break
  if rec is None:continue
  k=max(k for k in range(rec+1) if order[k] in X);j=order[k];rs=order[:k][::-1];a=2-2*p-c[j];h=0
  assert rs[-1] in G and (not c[j]%2 or len(res)>=2)
  for u in rs:
   if (h+c[j])%2==0:assert h>=a,(c,order,a,h)
   h+=c[u]
  assert a<=h<=a+2*p and (h+c[j])%2==0
  maps+=1
print('true first-positive-integral histories, fixed residue barrier and fractional mark payment',maps,flush=True)
