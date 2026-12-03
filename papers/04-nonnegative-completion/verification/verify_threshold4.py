#!/usr/bin/env python3
"""Exhaustive, exact finite verification for k(4)=14. No third-party modules.
Output optional: --certificates FILE writes all 52 explicit rectangle lists.
Run: python3 verify_threshold4.py --certificates certificates4.json
"""
import argparse
import json
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product

def tr(rows,n):
    return tuple(sum(1<<i for i,r in enumerate(rows) if (r>>j)&1) for j in range(n))

def meet(rows):
    return all(x&y for x,y in combinations(rows,2))

def permcols(rows,perm):
    return tuple(sorted(sum(1<<perm[j] for j in range(len(perm)) if x>>j&1) for x in rows))

def shapes4():
    # Each column permutation and each row permutation act independently.
    # Sorting rows accounts for the latter. No row/column transposition assumed.
    opts=[u for u in range(1,32) if 2<=u.bit_count()<=4]
    masks=set()
    for rows in combinations_with_replacement(opts,5):
        if sum(r.bit_count() for r in rows)>14 or not meet(rows):continue
        cols=tr(rows,5)
        if all(2<=c.bit_count()<=4 for c in cols) and meet(cols):
            masks.add(rows)
    total=len(masks);reps=[]
    while masks:
        rows=min(masks)
        orbit={permcols(rows,p) for p in permutations(range(5))}
        assert orbit<=masks
        masks-=orbit; reps.append(rows)
    return total,reps

def parity_signs(rows,q):
    # If positions (i,j), (k,j) comprise two rows' only shared
    # observation column, any unmergeable instance must have opposite signs
    # (zero vs positive) there. Impose the symmetric rule for two columns.
    edges=[(i,j) for i,r in enumerate(rows) for j in range(q) if r>>j&1]
    g={e:set() for e in edges}
    for is_col,ls in [(False,rows),(True,tr(rows,q))]:
        for a,b in combinations(range(len(ls)),2):
            m=ls[a]&ls[b]
            if m.bit_count()!=1:continue
            t=m.bit_length()-1
            u,v=((t,a),(t,b)) if is_col else ((a,t),(b,t))
            g[u].add(v);g[v].add(u)
    color={}; comps=[]
    for u in edges:
        if u in color:continue
        comp=[u];color[u]=0;comps.append(comp)
        for v in comp:
            for w in g[v]:
                if w in color:
                    if color[w]==color[v]:return
                else:color[w]=1-color[v];comp.append(w)
    for flips in product(range(2),repeat=len(comps)):
        out=[0]*len(rows)
        for flip,comp in zip(flips,comps):
            for i,j in comp:
                if color[i,j]^flip:out[i]|=1<<j
        yield tuple(out)

def forest(E):
    # Edges are bipartite, so ('r',i) and ('c',i) are distinct.
    parent={}
    def root(x):
        while x in parent:x=parent[x]
        return x
    for i,j in E:
        a,b=root(('r',i)),root(('c',j))
        if a==b:return False
        parent[a]=b
    return True

def covered(rows,pos,q,rsel,csel):
    """Return the positives in the rectangle, or None if it hits a zero or cycle."""
    E=[]
    for i,a in enumerate(rows):
        if not((rsel>>i)&1):continue
        hit=csel&a
        if hit&~pos[i]:return None
        E.extend((i,j) for j in range(q) if hit>>j&1)
    return frozenset(E) if E and forest(E) else None

def find_cover(rows,pos,q,budget):
    opts={};p=len(rows)
    for i in range(1,1<<p):
        for j in range(1,1<<q):
            E=covered(rows,pos,q,i,j)
            if E:opts[E]=(i,j)
    need=frozenset((i,j) for i,t in enumerate(pos) for j in range(q) if t>>j&1)
    @lru_cache(None)
    def go(left,b):
        if not left:return ()
        if not b:return None
        e=min(left)
        for E in sorted((s for s in opts if e in s and s<=left), key=lambda s:(-len(s),sorted(s))):
            tail=go(left-E,b-1)
            if tail is not None:return (opts[E],)+tail
        return None
    return go(need,budget)

def verify_cover(rows,pos,q,cover,budget):
    assert cover is not None and len(cover)<=budget
    target={(i,j) for i,t in enumerate(pos) for j in range(q) if t>>j&1}
    used=set()
    for rs,cs in cover:
        s=covered(rows,pos,q,rs,cs)
        assert s and not (s&used);used|=s
    assert used==target

def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    ap=argparse.ArgumentParser();ap.add_argument('--certificates');args=ap.parse_args()
    total,rs=shapes4();cert=[];orbits=0
    for rows in rs:
        n=0
        for pos in parity_signs(rows,5):
            cover=find_cover(rows,pos,5,4)
            verify_cover(rows,pos,5,cover,4)
            cert.append(dict(rows=rows,positive_rows=pos,rectangles=cover));n+=1
        if n:
            print('row masks',rows,'admissible sign assignments',n);orbits+=1
    print('sorted-row masks',total,'orbits',len(rs),'parity-compatible orbits',orbits,'certified sign assignments',len(cert))
    assert (total,len(rs),orbits,len(cert))==(1275,23,8,52)
    if args.certificates:
        with open(args.certificates,'w') as f:json.dump(cert,f,indent=1);f.write('\n')
if __name__=='__main__':main()
