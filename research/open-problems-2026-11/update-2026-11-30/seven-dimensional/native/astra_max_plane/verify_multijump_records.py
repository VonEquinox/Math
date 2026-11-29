"""Independent exact checks via subset DP/permutation, not the asymptotic proof."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, permutations,combinations,product
from math import factorial,comb
from collections import defaultdict
from decimal import Decimal,localcontext

@cache
def meander(c):
    # Count complete nonpositive paths, by last-step recursion in the RAW labelled walk.
    if not c:return F(1)
    if sum(c)>0:return F(0)
    return sum((meander(c[:i]+c[i+1:]) for i in range(len(c))), F(0))/len(c)

def direct_weight(c):
    n=len(c)
    return sum((F(1,s*comb(n,s)) for s in range(1,n+1) for a in combinations(c,s) if sum(a)==1),F(0))

ncase=nr=0
for n in range(1,10):
    for d in combinations_with_replacement((-4,-2,-1,0,1,2,3,5),n+1):
        if sum(d)!=2:continue
        f=sum((meander(d[:i]+d[i+1:]) for i,x in enumerate(d) if x>=2),F(0))
        assert f+direct_weight(d[:-1])==1,(d,f)
        ncase+=1
print('raw integer chart weight versus marked meanders',ncase,flush=True)

def U(a,B,t):
    p=sum(a)-sum(B)-t
    assert p>=0
    return (p+1)*meander(tuple(sorted(tuple(-x for x in a)+tuple(B)+(1,)*p)))

for k in range(1,5):
    for a in combinations_with_replacement([1,2,3,5],k):
        for r in range(0,4):
            for B in combinations_with_replacement([2,3,4],r):
                for t in range(0,1+sum(a)-sum(B)):
                    p=sum(a)-sum(B)-t
                    if p+k+r>14:continue
                    R=U(a,B,t)
                    if t==0:
                        val=F(1)-sum((U(a,B[:h]+B[h+1:],B[h]-1) for h in range(r)),F(0))/(p+2)
                    else:
                        x=U(a,B,t-1);zneg=sum((U(a[:i]+a[i+1:],B,t-ai-1) for i,ai in enumerate(a) if ai<t),F(0));zpos=sum((U(a,B[:h]+B[h+1:],t-1+B[h]) for h in range(r)),F(0));val=x+((k+r-1)*x-zneg-zpos)/(p+2)
                    assert R==val,(a,B,t,R,val);nr+=1
print('mixed-jump bridge and positive-deficit terminal recurrences',nr,flush=True)

def cycle(w,L,m):
    h=[0]
    for v in w[:-1]:h.append(h[-1]+v)
    classes=defaultdict(list)
    for i,x in enumerate(h):classes[x%L].append(i)
    pay=F(0)
    for ids in classes.values():
        rec=[i for i in ids if all(h[i]>h[k]-(m*L if k>=i else 0) for k in ids)]
        if len(rec)!=m:continue
        den=1
        for k,x in enumerate(rec):
            y=rec[(k+1)%len(rec)]
            arc=h[x:y] if y>x else h[x:]+h[:y]
            den*=len({z%L for z in arc})
        pay+=F(1,den)
    return pay

def part(d,L,m):
    # List ordered-by-least-label partitions into m hit blocks using a subset DP.
    N=len(d)
    h=[0]*(1<<N)
    for s in range(1,len(h)):
        t=s&-s;h[s]=h[s^t]+d[t.bit_length()-1]
    @cache
    def count(mask):
        if not mask:return 1
        t=mask&-mask;s=mask;z=0
        while s:
            if s&t and h[s]==L:z+=factorial(s.bit_count()-1)*count(mask^s)
            s=(s-1)&mask
        return z
    return F(factorial(m-1)*count((1<<N)-1),factorial(N-1))
count=0
for L,m in product((1,2,3),(2,3,4)):
    for n in range(1,6):
        for c in combinations_with_replacement((-1,0,1,2,3),n):
            d=(m*L-sum(c),)+c
            v=part(d,L,m)
            assert (v==1)==(all(x%L==0 and x<=L for x in d)),(d,L,m,v)
            words=set(permutations(c))
            val=sum((cycle((d[0],)+w,L,m) for w in words),F(0))/len(words)
            assert val==v,(d,L,m,val,v)
            count+=1
print('arbitrary-residue multipartition circle identity, value 1 iff all integral steps <=1:',count,flush=True)

# Optional directly computable homogeneous large examples.  The proposal is NOT fitted.
if __name__=='__main__':
    from scipy.special import gammaln as lg
    import numpy as np
    for A in [4,8,16,32,64]:
        q=A*A
        for B in [[A+2,A+2],[A,2*A],[A*A,A*A]]:
            p=A*q+2-sum(B);n=p+q+len(B)-1
            w=0.0
            for ts in product((0,1),repeat=len(B)-1):
                j=np.arange(q+1);u=1+A*j-sum(z*b for z,b in zip(ts,B));k=j+u+sum(ts);v=(u>=0)&(u<=p)&(k>=1);u,j,k=u[v],j[v],k[v]
                logw=(lg(q+1)-lg(j+1)-lg(q-j+1))+(lg(p+1)-lg(u+1)-lg(p-u+1))-(lg(n+1)-lg(k+1)-lg(n-k+1))-np.log(k)
                w+=np.exp(logw).sum()
            print(f'A={A} q={q} B={B} n={n} n(1-w) approx={n*(1-w):.7f}')
