"""Independent raw-permutation neutral-excursion decomposition. No ladder recursion or WH identities."""
from itertools import permutations,combinations_with_replacement,product
from collections import Counter,defaultdict
from functools import lru_cache
from math import factorial,gcd,prod
from random import Random
def lowbits(t):
    while t:
        i=t&-t;yield i.bit_length()-1;t-=i
def masks(t):
    m=t
    while t:yield t;t=(t-1)&m
def accounting(v,trees=False):
    n=len(v);h=sum(v);assert h!=0 and all(v)
    if h<0:v=tuple(-x for x in v);h=-h
    allmask=(1<<n)-1
    c=[0]*(allmask+1);beta={};N=Counter();core_i=defaultdict(Counter)
    for A in range(1,allmask+1):
        i=A&-A;c[A]=c[A^i]+v[i.bit_length()-1]
    for pi in permutations(range(n)):
        H=[0];a=0
        for i in pi:a+=v[i];H.append(a)
        if 0 in H[1:]:continue
        assert H[n]==h
        N[pi[0]]+=1
        # Position j just after last retained label, 1<=j<=n; dummy at n+1.
        j=1;A=1<<pi[0]
        while j<=n:
            a=H[j];s=1 if a>0 else -1;z=j;k=j+1
            while k<=n and (H[k]-a)*s>=0:
                if H[k]==a:z=k
                k+=1
            if z==n:break
            A|=1<<pi[z];j=z+1
        assert c[A]==h and (A>>pi[0]&1)
        core_i[A][pi[0]]+=1
    for A,C in core_i.items():
        assert set(C)==set(lowbits(A)) and len(set(C.values()))==1,(v,A,C)
        beta[A]=next(iter(C.values()))
    assert sum(beta.values())==factorial(n-1)
    assert all(sum(z for A,z in beta.items()if A>>i&1)==N[i]for i in range(n))
    assert sum(x*N[i]for i,x in enumerate(v))==h*factorial(n-1)
    expected={A for A in masks(allmask)if c[A]==h and sum(max(0,v[i])for i in lowbits(A))>=A.bit_count()*gcd(*(abs(v[i])for i in lowbits(A)))}
    assert set(beta)==expected,(v,h,beta,expected)
    words=0
    if trees:
        @lru_cache(None)
        def R(U):
            if not U:return 1
            if c[U]:return 0
            out=0
            for pi in permutations(lowbits(U)):
                a=0
                for j in pi:
                    a+=v[j]
                    if a<0:break
                else:out+=1
            return out
        @lru_cache(None)
        def Rpower(U,k):
            if k==0:return int(not U)
            return Rpower(U,k-1)+sum(R(L)*Rpower(U^L,k-1)for L in masks(U))
        @lru_cache(None)
        def cyc(U):
            if not U:return 1
            i=U&-U
            return sum(factorial(B.bit_count()-1)*cyc(U^B)for B in masks(U)if B&i and c[B]==0)
        for U in range(allmask+1):
            if c[U]==0:assert R(U)==cyc(U)
        for A in (B for B in masks(allmask)if c[B]==h):
            z=tuple(v[i]for i in lowbits(A))+(-h,)
            r=len(z);deg=[0]*r
            supplies={i for i,b in enumerate(z)if b>0}; non=set(range(r))-supplies
            # Prüfer: an independently generated raw labelled (not plane) spanning-tree catalogue.
            plane=0
            for code in product(range(r),repeat=r-2):
                words+=1
                if sum(i in supplies for i in code)!=len(non)-1:continue
                deg=[1]*r
                for i in code:deg[i]+=1
                rem=deg.copy();res=list(z)
                for k in code:
                    j=next(j for j in range(r)if rem[j]==1)
                    if z[j]*z[k]>=0 or res[j]*z[j]<=0:break
                    res[k]+=res[j];rem[k]-=1;rem[j]=0
                else:
                    i,j=(k for k in range(r)if rem[k])
                    if z[i]*z[j]<0 and res[i]*z[i]>0 and res[j]*z[j]>0:
                        plane+=prod(factorial(d-1)for d in deg)
            assert beta.get(A,0)==plane*Rpower(allmask^A,A.bit_count()),(v,A,beta.get(A,0),plane)
    return factorial(n),len(beta),words
if __name__=='__main__':
    N=E=B=W=0; rng=Random(620262)
    for n in range(1,7):
        for v in combinations_with_replacement((-3,-1,1,2,3),n):
            if sum(v)==0:continue
            e,b,w=accounting(v,trees=n<=4 or n==5 and rng.random()<.13)
            N+=1;E+=e;B+=b;W+=w
        print('complete through n',n,'lists',N,'label orders',E,'positive cores',B,'unrestricted Pruefer codes for cross-check',W,'PASS',flush=True)
    for n,m in ((7,25),(8,10),(9,2)):
        for j in range(m):
            while True:
                v=tuple(rng.choice((-7,-5,-3,-1,1,2,3,5,7))for i in range(n))
                if sum(v):break
            e,b,w=accounting(v);N+=1;E+=e;B+=b;W+=w
        print('random through n',n,'lists',N,'label orders',E,'positive cores',B,'unrestricted Pruefer codes',W,'PASS',flush=True)
