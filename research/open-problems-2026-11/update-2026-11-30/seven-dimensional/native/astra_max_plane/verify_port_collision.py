#!/usr/bin/env python3
"""Independent exact type test for the partition collision lemma by binary contingency counts."""
from functools import lru_cache
from itertools import combinations
from math import prod,factorial,comb
from fractions import Fraction
@lru_cache(None)
def ints(e,h):
    if not e:return ((),)
    return tuple((i,)+x for i in range(1,min(h,e)+1) for x in ints(e-i,i))
@lru_cache(None)
def zero(R,C):
    if not R:return int(not C)
    r,*rest=R
    if r>len(C):return 0
    # Each actual column is labelled; repeated nonzero marginals are still distinct.
    z=0
    for S in combinations(range(len(C)),r):
        t=list(C)
        for i in S:t[i]-=1
        z+=zero(tuple(rest),tuple(sorted((j for j in t if j>0),reverse=True)))
    return z
def run(e):
    F=factorial(e);M=comb(e,2);t=ints(e,e);cases=0
    for ix,R in enumerate(t):
        if max(R)==1:continue
        for C in t[ix:]:
            if max(C)==1:continue
            z=zero(R,C)*prod(factorial(x) for x in R+C)
            v=Fraction(F-z,F);a=e-len(R);b=e-len(C)
            assert v>=min(Fraction(1,e),Fraction(a+b-1,M)),(e,R,C,v)
            cases+=1
    print(f'E={e}: {cases} nontrivial row/column-type pairs, exact collision bound PASS',flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--max-e',type=int,default=12);a=p.parse_args()
    for e in range(2,a.max_e+1):run(e)
