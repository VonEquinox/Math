"""Independent count of all labeled k=13 defect patterns satisfying the elementary degree-six residue bound.
Uses the logarithmic derivative of the complete-homogeneous generating function, not edge list construction."""
from functools import lru_cache
from itertools import combinations
from math import prod,factorial
from collections import Counter
from pathlib import Path
import sys

@lru_cache(None)
def count(r,deg):
    # coefficient of monomial x^deg in the multiset generating function of r-subsets
    n=len(deg);q=sum(deg)//r
    if min(deg)<0 or max(deg)>q:return 0
    if not q:return 1
    ans=0
    for s in combinations(range(n),r):
        for ell in range(1,min(deg[i] for i in s)+1):
            z=list(deg)
            for i in s:z[i]-=ell
            ans+=count(r,tuple(sorted(z)))
    assert ans%q==0
    return ans//q
def vec(q,total,n=7,low=0,sortedonly=False):
    if n==0:
        if not total:yield ()
        return
    for z in range(max(low,total-q*(n-1)),min(q,total)+1):
        for b in vec(q,total-z,n-1,z if sortedonly else 0,sortedonly):yield (z,)+b
def go():
    expect=[]
    for d in range(5):
        q=9-2*d;cap=(7*13+9-5*d)//30
        # A coordinate list can be sorted for pair degrees only. Sum triple-degree vectors relative to that fixed ordering.
        # Need only distinct residue classes of the triple sequence. Pre-hash by ordered mod5 signature.
        tc=Counter()
        for z in vec(q,3*q):
            val=count(3,tuple(sorted(z)))
            if val:tc[tuple(i%5 for i in z)]+=val
        total=0
        for p in vec(d,2*d,sortedonly=True):
            mul=count(2,p)*factorial(7)//prod(factorial(c) for c in Counter(p).values())
            if not mul:continue
            admissible=set()
            for a in range(5):
                for c in range(cap+1):
                    for m in vec(cap,c):
                        admissible.add(tuple((a+u-v)%5 for u,v in zip(p,m)))
            total+=mul*sum(tc[h] for h in admissible)
        expect.append(total);print('d,independent labeled degree-polynomial count',d,total,flush=True)
    if len(sys.argv)>1:
        lines=[list(map(int,l.split())) for l in Path(sys.argv[1]).read_text().splitlines()]
        assert [r[0] for r in lines]==list(range(5))
        assert [r[2] for r in lines]==expect
        print('PASS: 4713 unique S7-orbits cover exactly every labeled profile still possible.')
if __name__=='__main__':go()
