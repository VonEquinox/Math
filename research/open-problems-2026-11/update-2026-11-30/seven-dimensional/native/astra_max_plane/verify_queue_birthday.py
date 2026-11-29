from math import comb,perm
from fractions import Fraction as F
from itertools import combinations_with_replacement
from collections import Counter
from random import Random
def queue(d):
    n=len(d);size=1<<n;sm=[0]*size;good=[0]*size;good[0]=1;cnt=[1]+[0]*n
    for m in range(1,size):
        u=m&-m;j=m.bit_count();sm[m]=sm[m^u]+d[u.bit_length()-1]
        if sm[m]<j:continue
        s=0;x=m
        while x:a=x&-x;s+=good[m^a];x^=a
        good[m]=s;cnt[j]+=s
    return sum(F(cnt[j],perm(n,j)) for j in range(n))
def water(d):
    n=len(d)
    if sum(d)<=n:return d
    lo=0;hi=n
    while hi-lo>1:
        mi=(lo+hi)//2
        if sum(min(x,mi) for x in d)<n:lo=mi
        else:hi=mi
    e=[min(x,lo) for x in d];r=n-sum(e)
    for i,x in enumerate(d):
        if x>=hi and r:e[i]+=1;r-=1
    assert sum(e)==n;return e
def rr(e):
    n=len(e);s=[1]+[0]*n
    for x in e:
        for j in range(n,0,-1):s[j]+=x*s[j-1]
    a=[F(s[j],comb(n,j)) for j in range(n+1)]
    return a,sum(a[j]*(n-j)/n for j in range(n))
def check(d):
    n=len(d);e=water(d);H=n-sum(e);S=sum(x*(x-1) for x in e);zz=queue(d);a,R=rr(e)
    assert zz>=R
    if e==d:assert zz<=2*R
    for j in range(n+1):
        assert (1-a[j])*n*max(1,n-1)<=j*H*max(1,n-1)+comb(j,2)*S
        for k in range(n-j+1):assert a[j+k]<=a[j]*a[k]
    # lower 8 EZ (1+H+sqrt(S))>=N exactly
    t=n-8*zz*(1+H);assert t<=0 or t*t<=S*(8*zz)**2
    if zz>36:
        v=36*n*n/zz-(1+H)**2-S;assert v>=0 and v*v>=4*(1+H)**2*S
    return int(sum(d)>n)
ct=Counter()
for n in range(1,8):
    for d in combinations_with_replacement([0,1,2,n+1,3*n+1],n):ct[check(d)]+=1
r=Random(6789)
for z in range(320):
    n=r.randint(4,13); d=tuple(r.choice((0,0,0,1,2,3,4,n,n**2)) for i in range(n));ct[check(d)]+=1
for q in range(3,25):
    n=q*q;ee=water([n]*q+[0]*(n-q)); assert ee==[q]*q+[0]*(n-q)
    K=q*q*(q-1);assert sum(i*(i-1) for i in ee)==K
print('PASS uncapped,capped=',[ct[i] for i in range(2)], 'squared-sharp families',22)
