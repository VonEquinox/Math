#!/usr/bin/env python3
"""Exact raw subset-sum counts versus all three no-singleton equality families."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, lcm
import argparse

def classification(v,h):
    v=[x for x in v if x]
    if any(x==h for x in v):raise ValueError("singleton")
    if len(v)==2 and sum(v)==h:return True
    if sum(v)>=h and all((x>0 and 2*x==h) or (x<0 and 2*x%h==0) for x in v):return True
    return sum(v)==h and all(x in (-h,2*h) for x in v)

def sums(v):
    d={(0,0):1}
    for x in v:
        hit=defaultdict(int)
        for (s,a),c in d.items():
            hit[s,a]+=c
            hit[s+1,a+x]+=c
        d=hit
    return d

@lru_cache(None)
def scaled_wt(n):
    ds=[s*comb(n,s) for s in range(1,n+1)]
    D=lcm(*ds); return 2*D,[0]+[2*D//x for x in ds]

def verify(nmax,vmax,hmax):
    tested=eq=0
    for n in range(1,nmax+1):
        bound,weights=scaled_wt(n)
        for v in combinations_with_replacement(range(-vmax,vmax+1),n):
            d=sums(v)
            for h in range(1,hmax+1):
                if h in v:continue
                w=sum(weights[s]*d.get((s,h),0) for s in range(1,n+1))
                b=classification(v,h)
                assert 2*w<=bound and (2*w==bound)==b,(v,h,w,bound,b)
                tested+=1;eq+=int(b)
        print('n=%d cumulative %d comparisons; %d equality' %(n,tested,eq),flush=True)
    return tested,eq

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--nmax',type=int,default=7)
    p.add_argument('--vmax',type=int,default=4)
    p.add_argument('--hmax',type=int,default=7)
    a=p.parse_args()
    print('PASS exact classifications, equalities =',verify(a.nmax,a.vmax,a.hmax))
