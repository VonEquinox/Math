"""Monotone cut-multigraph upper envelope for every actual 17-sheet 5D fold.

Uses the previously justified conservative 1951-type atlas, with at most
288 strictly closed graph classes removed. A contributing actual graph or
an enlargement preserving the actual cuts must be in this atlas.
"""
from pathlib import Path
from functools import lru_cache
from itertools import combinations,permutations
import numpy as np
from seven19_seed_price_replay import CUT,cube
from seven19_grid_twofold_checker import blocks

D=Path(__file__).resolve().parent.parent/'astra_cube6'/'small'
E=list(combinations(range(6),2))
P=tuple(3**i for i in range(15))

@lru_cache(None)
def roots():
    F=set(map(int,(D/'five7-negative-graphids.txt').read_text().split()))
    T=[tuple(map(int,r.split()))for r in(D/'mg-7-17.txt').read_text().splitlines()]
    assert len(F)==288 and len(T)==1951
    R=np.array([a for j,c,*a in T if j not in F and c>=6],dtype='i4')
    maps=np.array([[P[E.index(tuple(sorted((p[i],p[j]))))]for i,j in E]
                   for p in permutations(range(6))],dtype='i4')
    z=np.unique((R@maps.T).ravel())
    assert len(z)==843850,len(z)
    return z

@lru_cache(None)
def hull():
    A=np.zeros(3**15,dtype=bool)
    A[roots()]=True
    for p in P:
        R=A.reshape(-1,3,p)
        R[:,1]|=R[:,2]
        R[:,0]|=R[:,1]
    return A

@lru_cache(None)
def incidence_bits():
    # A genuinely independent method for queries: AND labelled graph
    # incidence bitsets, not the ternary downward transform.
    A=roots()
    return [tuple(int.from_bytes(np.packbits(A//k%3>=a,bitorder='little'),'little')
                  for a in (1,2)) for k in P]

@lru_cache(None)
def explicit(z):
    v=-1
    for k,b in zip(P,incidence_bits()):
        a=z//k%3
        if a:
            v&=b[a-1]
            if not v:
                return False
    return True

@lru_cache(None)
def masks(d):
    x=[s[0]for s in blocks(d)]
    return {d&CUT[e]:e for e in combinations(x,2)}

def check(G,S,cold=False,extra=()):
    B=[CUT[e]for e in G]+list(S);F=set();seen=set(extra);U=hull()
    for e in G:
        d=cube^CUT[e];C=masks(d);U0={C[h&d]for h in B if h&d in C}
        for f in U0:
            seen.add(d&(cube^CUT[f]))
    for v in sorted(seen):
        R=list(masks(v))
        assert len(R)==15 and v.bit_count()==31
        b=[h&v for h in B]
        if b.count(0)!=2:return ('five-dimensional improper actual double-fold loss',v),F
        h=[b.count(x)for x in R]
        if max(h)>2:return ('five-dimensional cut multiplicity >2',v),F
        z=sum(i*p for i,p in zip(h,P))
        if cold:assert U[z]==explicit(z)
        if not U[z]:return ('five-dimensional fixed graph has no admissible supergraph',v,z),F
        for i,p,r in zip(h,P,R):
            if i<2 and cold:assert U[z+p]==explicit(z+p)
            if i==2 or not U[z+p]:F.add(v^r)
    return None,F

if __name__=='__main__':
    from seven19_seed_price_replay import E as E0
    import sys
    for s in sys.argv[1:]:
        g=int(s);G=[e for i,e in enumerate(E0)if g>>i&1]
        reason,F=check(G,(),True)
        print(g,reason,len(F),'five-dimension complete folded prohibitions',flush=True)
