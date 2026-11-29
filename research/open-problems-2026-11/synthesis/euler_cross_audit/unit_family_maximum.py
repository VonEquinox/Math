"""Exhaustive Boolean-trace proof check for the exact common weight upper curve."""
from itertools import combinations
from math import comb,lcm
import sys
def weak(s,k):
    for q in combinations(range(s+k-1),k-1):
        Q=(-1,*q,s+k-1)
        yield tuple(Q[i+1]-Q[i]-1 for i in range(k))
def verify(n):
    v=list(range(1,1<<n)); N=n+1
    P=set()
    for p in weak(n-1,N):
        a=[1-x for x in p]
        S=sum(1<<i for i,m in enumerate(v) if sum(a[j+1] for j in range(n) if m>>j&1)==1)
        P.add(S)
    assert len(P)==comb(2*n-1,n)
    C={(1<<len(v))-1}
    for S in P:
        C.update([S&T for T in C])
    den=lcm(*(k*comb(n,k) for k in range(1,n+1)))
    w=[den//(j.bit_count()*comb(n,j.bit_count()))for j in v]
    best=[-1]*(1+len(P))
    for T in C:
        c=sum(S&T==T for S in P)
        if c==0: continue
        mass=0; t=T
        while t:
            one=t&-t;t^=one;mass+=w[one.bit_length()-1]
        if mass>best[c]:best[c]=mass
    for q in range(len(P)-1,0,-1):best[q]=max(best[q],best[q+1])
    for q in range(1,len(P)+1):
        k=next(k for k in range(n+1) if q<=comb(n-1+k,k))
        assert best[q]*n==den*(n-k),(n,q,best[q],den,k)
    print('n',n,'planes',len(P),'closure traces',len(C),'all family sizes PASS',flush=True)
for n in range(2,1+int(sys.argv[1] if len(sys.argv)>1 else 6)):verify(n)
