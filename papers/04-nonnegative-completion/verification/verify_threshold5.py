#!/usr/bin/env python3
"""Regenerate all rank-5 cores with no shape files/dependencies and verify every sign case.
Python 3 standard library. Uses verify_threshold4.py and check5.py alongside this file.
"""
import argparse
from itertools import combinations,combinations_with_replacement,permutations,product
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
from check5 import run

def shapes(p,q,r,limit):
    masks_by_deg=[[sum(1<<i for i in s) for s in combinations(range(q),d)] for d in range(r+1)]
    fullpairs=(1<<(q*(q-1)//2))-1
    prs=list(combinations(range(q),2))
    pmask=[sum(1<<h for h,(i,j) in enumerate(prs) if a>>i&1 and a>>j&1) for a in range(1<<q)]
    shapeset=set()
    for dsinc in combinations_with_replacement(range(2,r+1),p):
        D=dsinc[::-1]
        if not (2*q<=sum(D)<=limit):continue
        rem=[sum(d*(d-1)//2 for d in D[h:]) for h in range(p+1)]
        if rem[0]<len(prs):continue
        # Only ties in the sorted row degrees can be permuted.
        groups=[tuple(i for i,w in enumerate(D) if w==d) for d in sorted(set(D),reverse=True)]
        perms=[sum(perm,()) for perm in product(*(permutations(g) for g in groups))]
        # maps of column bits under all allowed row permutations
        pmap=[[sum(1<<i for i,j in enumerate(k) if m>>j&1) for m in range(1<<p)] for k in perms]
        def grow(rows,cs,seen):
            h=len(rows)
            if h==p:
                if seen==fullpairs and all(2<=m.bit_count()<=r for m in cs):
                    shapeset.add(min(tuple(sorted(pm[m] for m in cs)) for pm in pmap))
                return
            # Columns equal on previous rows can freely swap. Test only initial
            # segments per class. Classes are always contiguous, by induction.
            equalnext=sum(1<<j for j in range(1,q) if cs[j-1]==cs[j])
            for x in masks_by_deg[D[h]]:
                if equalnext&x&~(x<<1) or any(x&a==0 for a in rows):continue
                nxt=seen|pmask[x]
                if (fullpairs^nxt).bit_count()>rem[h+1]:continue
                cs2=tuple(c|(((x>>j)&1)<<h) for j,c in enumerate(cs))
                if any(c.bit_count()>r or (c.bit_count()+p-h-1<2) for c in cs2):continue
                grow((*rows,x),cs2,nxt)
        grow((),(0,)*q,0)
    return shapeset

def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    a=argparse.ArgumentParser();a.add_argument('--export',metavar='DIRECTORY',help='save complete shapes and rank-one rectangle certificates');args=a.parse_args()
    expected={(6,6):(1447,668,268996,7059),(6,7):(69,7,38,1),(6,8):(0,0,0,0),(7,7):(0,0,0,0)}
    with TemporaryDirectory() as temp:
        d=Path(args.export or temp);d.mkdir(exist_ok=True,parents=True)
        for (p,q),ex in expected.items():
            sh=shapes(p,q,5,20)
            path=d/f'shapes5_{p}{q}.txt'
            path.write_text(''.join(' '.join(map(str,s))+'\n' for s in sorted(sh)))
            c,bad=run(p,q,d,bool(args.export))
            got=(c['shapes'],c['parity shapes'],c['parity signs'],c['no merge signs'])
            assert not bad and got==ex,(p,q,got,ex)
    print('All 7060 no-merge sign patterns have verified universal forest certificates.')
if __name__=='__main__':main()
