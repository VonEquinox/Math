"""Marked C6 in a genuine twofold 5D 17/7 quotient.

Prior cold proof: some new cut must be a chord, and in the seven-cut case
the only new cut is a diameter. Once a nondiameter extra actual cut has
already been anchored, the true-cut target is therefore at least eight.
"""
from functools import lru_cache
from itertools import combinations
from seven19_seed_price_replay import cube,CUT
from seven19_grid_twofold_checker import blocks

@lru_cache(None)
def cycles(G):
    B=[CUT[e] for e in G]
    out={}
    for e,f in combinations(G,2):
        d=(cube^CUT[e])&(cube^CUT[f])
        labels=[q[0]for q in blocks(d)]
        if len(labels)!=6:
            continue
        C={d&CUT[x]:x for x in combinations(labels,2)}
        V=[h&d for h in B if h&d]
        if len(V)!=6 or not all(h in C for h in V) or len(set(V))!=6:
            continue
        A={u:set()for u in labels}
        for h in V:
            a,b=C[h];A[a].add(b);A[b].add(a)
        if any(len(x)!=2 for x in A.values()):continue
        R={labels[0]}
        for i in labels:
            R=set().union(*(A[u]for u in R))|R
        if len(R)!=6:continue
        chord=set(C)-set(V)
        diam={h for h in chord if not A[C[h][0]]&A[C[h][1]]}
        assert len(chord)==9 and len(diam)==3
        out[d]=(frozenset(C),frozenset(chord),frozenset(diam))
    return out

def target(G,S):
    out={}
    for d,(C,Q,V) in cycles(tuple(G)).items():
        br=[h&d for h in S if (h&d) in C]
        out[d]=8 if any(h not in V for h in br) else 7
    return out
