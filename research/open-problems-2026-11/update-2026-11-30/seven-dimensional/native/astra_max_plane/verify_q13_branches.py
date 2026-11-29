"""Direct exact subset weights, independent subset DP for first hitting-time distributions."""
from fractions import Fraction as F
from math import comb
from collections import Counter
from itertools import combinations_with_replacement
from functools import lru_cache
@lru_cache(None)
def bulk(l):
    m=len(l); cnt=Counter(l); items=tuple(cnt); N=tuple(cnt[a] for a in items)
    # Number of surviving orderings of labelled prefixes, collected by unordered type.
    d={N:1}; hit=[F(0)]*(m+1); falling=1
    for j in range(1,m+1):
        e=Counter(); falling*=m-j+1
        for R,v in d.items():
            s=sum(a*(k-i) for a,k,i in zip(items,N,R))
            for i,(a,k) in enumerate(zip(items,R)):
                if not k:continue
                if s+a==1:hit[j]+=F(v*k,falling)
                else:
                    L=list(R);L[i]-=1;e[tuple(L)]+=v*k
        d=e
    return 1-sum(hit),tuple(hit)
def w(c):
    n=len(c);d={(0,0):1}
    for x in c:
        e=Counter(d)
        for (j,h),v in d.items():e[j+1,h+x]+=v
        d=e
    return sum(F(d.get((j,1),0),j*comb(n,j)) for j in range(1,n+1))
Z=(F(-3),F(-1),F(0),F(1),F(2)); frac=(F(-3,2),F(1,3),F(1,2),F(5,2)); tests=Counter()
for n in range(1,8):
  for c in combinations_with_replacement(sorted(Z+frac),n):
    ww=w(c); a=tuple(x for x in c if x.denominator==1 and x<=1);b=n-len(a);t=sum(x.denominator!=1 for x in c)
    if t:
        p,hit=bulk(a);Q=p+sum(v*(1-F(comb(n-j,b),comb(n,b))) for j,v in enumerate(hit) if v)
        assert F(t,2*b)*Q<=1-ww<=Q and t+2*(b-t)<=2*n*(1-ww)
        et=sum(j*v for j,v in enumerate(hit)); assert p+et/n<=Q<=p+b*et/n
        if b==1:assert Q==1-ww;tests['one-exception']+=1
        tests['arbitrary-real-first-defect']+=1
    if not b:
        p=sum(x==1 for x in c);d=-sum(c);nf,hit=bulk(a)
        assert 1-ww==nf
        if d<0:assert 1-ww==0 and sum(j*v for j,v in enumerate(hit))<=F(n,-d)
        else:assert 1-ww>=max(F(1,p+1),F(d,3*n))
        tests['signedbounded']+=1
    if all(x>=0 for x in c):
        z=[x for x in c if x];m=len(z);p=z.count(1);s=sum(x<1 for x in z)
        if m==0:assert ww==0
        else:
            upper=F(p,m)+(F(comb(s,2),2*comb(m,2)) if m>1 else 0)
            assert F(p,m)<=ww<=upper
        tests['nonnegative']+=1
for p in range(1,26):
    c=(1,)*p+(-1,)*p+(F(1,3),); ww=w(c);assert 1-ww==F(4**p,(2*p+1)*comb(2*p,p));tests['bridge']+=1
print('PASS',dict(sorted(tests.items())))
