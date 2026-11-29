"""Exact coefficientwise audit: labelled binary atom trees versus first-hit words counted by taboo DP."""
from collections import defaultdict
from fractions import Fraction as Q
from math import factorial,comb,gcd
from functools import lru_cache
from itertools import combinations_with_replacement
from random import Random
import sys
def nonempty(m):
    s=m
    while s: yield s;s=(s-1)&m
def bits(m):
    while m:
        t=m&-m;yield t;m^=t
def check(v):
    n=len(v);end=1<<n
    c=[0]*end
    for S in range(1,end):
        i=S&-S;c[S]=c[S^i]+v[i.bit_length()-1]
    pos=[1]+[0]*(end-1);Z=[0]*end;R=[1]+[0]*(end-1)
    for S in range(1,end):
        t=sum(pos[S^i]for i in bits(S))
        if c[S]>0:pos[S]=t
        if c[S]==0:
            Z[S]=t
            R[S]=sum(Z[T]*R[S^T]for T in nonempty(S))
    # L[S] is the mask->multiplicity dictionary of labelled leaves in a strict signed tree.
    L=[{}for _ in c];P=[{}for _ in c]
    tests=terms=0
    @lru_cache(None)
    def taboo(S,h):
        if not S:return 1
        if c[S]==h:return 0
        return sum(taboo(S^i,h)for i in bits(S))
    for S in range(1,end):
        h=c[S]
        if not h:continue
        f=defaultdict(int)
        for i in bits(S):
            if c[i]==h and R[S^i]:f[i]+=R[S^i]
        for T in nonempty(S):
            U=S^T
            if c[T]>0>c[U]:
                for A,x in L[T].items():
                    for B,y in L[U].items():f[A|B]+=x*y
        L[S]=f
        d=defaultdict(int)
        for A,z in f.items():d[A,1]+=z
        for T in nonempty(S):
            U=S^T
            if c[T]*h>0 and c[U]*h>0:
                for A,x in L[T].items():
                    for (B,k),y in P[U].items():d[A|B,k+1]+=x*y
        P[S]=d
        H=defaultdict(Q)
        for (A,k),x in d.items():H[A]+=Q(x,k)
        assert all((A&S)==A and c[A]==h and x>0 and all(c[i]for i in bits(A))for A,x in H.items())
        # For either sign, -v interchanges suppliers and demand labels, preserving the calculation.
        positive=lambda A: sum(max(0,c[i]*(1 if h>0 else -1))for i in bits(A))
        expect={A for A in nonempty(S) if c[A]==h and all(c[i]for i in bits(A))
                and positive(A)>=A.bit_count()*gcd(*(abs(c[i])for i in bits(A)))}
        assert set(H)==expect,(v,S,H,expect)
        assert sum(H.values())==factorial(S.bit_count()-1),(v,S,f,H)
        for i in bits(S):
            marked=sum(x for A,x in H.items()if A&i)
            assert marked==taboo(S^i,h),(v,S,i,h,marked,taboo(S^i,h))
            tests+=1
        terms+=len(H)
    return tests,terms
def main():
    q=r=z=0
    for n in range(1,6):
        for v in combinations_with_replacement(range(-2,4),n):
            x,y=check(v);q+=1;r+=x;z+=y
        print('systematic n<=%d: %d lists, %d exact marked-label coefficients, %d positive hit-skeleton terms PASS'%(n,q,r,z),flush=True)
    rng=Random(407299)
    for n,M in [(6,85),(7,50),(8,25),(9,5)]:
        for _ in range(M):
            v=tuple(rng.randint(-6,9)for i in range(n));x,y=check(v);q+=1;r+=x;z+=y
        print('plus random to n=%d: %d lists, %d exact marked-label coefficients, %d positive hit-skeleton terms PASS'%(n,q,r,z),flush=True)
if __name__=='__main__':main()
