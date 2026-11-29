"""Exact simultaneous full-cut response of one real row across forest contractions."""
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations,product
import random,sys,math

@lru_cache(None)
def forest(n,E):
    H=[[]for _ in range(n)]
    for k,(u,v)in enumerate(E):
        H[u].append((v,k));H[v].append((u,k))
    def comp(u,omit=-1):
        seen=1<<u;V=[u]
        for i in V:
            for j,k in H[i]:
                if k==omit or seen>>j&1:continue
                seen|=1<<j;V.append(j)
        return seen
    R={comp(u)for u in range(n)}
    assert sum(s.bit_count()for s in R)==n and len(R)+len(E)==n
    A=tuple(comp(u,k)for k,(u,v)in enumerate(E))
    assert all(a>>u&1 and not(a>>v&1)for a,(u,v)in zip(A,E))
    return tuple(sorted(R)),A

def sum_on(s,a):
    return sum(v for i,v in enumerate(a)if s>>i&1)

def intervals(a,d,E):
    n=len(a);R,A=forest(n,E)
    t=tuple(sum_on(s,a)for s in A)
    U=tuple(sum_on(s,a)for s in R)
    W=[]
    for u,v in combinations(range(n),2):
        if any(m!=d*((r>>u&1)+(r>>v&1))for m,r in zip(U,R)):continue
        D=sum(1<<i for i,(r,t0) in enumerate(zip(A,t))if t0!=d*((r>>u&1)+(r>>v&1)))
        joined=any((r>>u&r>>v)&1 for r in R)
        P=sum(1<<i for i,r in enumerate(A)if (r>>u^r>>v)&1) if joined else None
        if joined and P&D==P:continue
        W.append((D,P,u,v))
    return W

def responses(a,d,E):
    W=intervals(a,d,E);F=set()
    for S in range(1<<len(E)):
        if any(S&D==D and (P is None or S&P!=P)for D,P,_,_ in W):F.add(S)
    return F

def literal(a,d,E):
    n=len(a);F=set()
    for S in range(1<<len(E)):
        B=list(range(n))
        for i,(u,v)in enumerate(E):
            if S>>i&1:
                c=B[v];f=B[u];B=[f if t==c else t for t in B]
        V=defaultdict(int)
        for k,t in enumerate(B):V[t]+=a[k]
        if list(V.values()).count(d)==2 and all(v in (0,d)for v in V.values()):
            F.add(S)
    return F

def polynomial(a,d,E):
    n=len(a);R,_=forest(n,E);H=[[]for _ in range(n)]
    for u,v in E:H[u].append(v);H[v].append(u)
    def dp(u,p):
        F={(a[u],0):1}
        for v in H[u]:
            if v==p:continue
            X=dp(v,u);T=defaultdict(int)
            for (w,r),f in F.items():
                for (z,s),q in X.items():
                    T[w+z,r+s+1]+=f*q
                    if z in (0,d):T[w,r+s]+=f*q
            F=T
        return F
    P={0:1}
    for r in R:
        V=defaultdict(int)
        for (w,m),c in dp((r&-r).bit_length()-1,-1).items():
            if w not in (0,d):continue
            for k,v in P.items():V[k+m]+=c*v
        P=V
    return dict(P)

def main():
    from math import comb
    rng=random.Random(77849);tested=0
    for n in range(3,10):
        for t in range(560):
            d=rng.randrange(1,6)
            a=[rng.randrange(-5,6)for _ in range(n-1)]
            a.append(2*d-sum(a));rng.shuffle(a)
            V=list(range(n));rng.shuffle(V);E=[]
            for j in range(1,n):
                if rng.randrange(6):E.append(tuple(sorted((V[j],V[rng.randrange(j)]))))
            E=tuple(sorted(E));f=responses(a,d,E)
            assert f==literal(a,d,E),(n,a,d,E)
            assert polynomial(a,d,E)==dict(Counter(s.bit_count()for s in f)),(n,a,d,E)
            tested+=1
    print('PASS three exact independent forest responses',tested)
if __name__=='__main__':
    main()
