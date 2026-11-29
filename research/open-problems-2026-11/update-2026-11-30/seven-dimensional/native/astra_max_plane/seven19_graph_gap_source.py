"""Required actual future cut lifts via lower AND upper cut-graph envelopes.

Each prospective quotient cut graph must extend already fixed projected
cuts, and use only directions attainable by exact native 7D lift traces
with the current admissibility tests. An incidence hitting set of the
remaining graph differences defines a rigorous branch source menu.
"""
from functools import lru_cache
from collections import Counter
from itertools import combinations
from pathlib import Path
import sys,json
import numpy as np
from seven19_seed_price_replay import E,CUT,cube,oracle
from seven19_grid_twofold_checker import maximal_sources,blocks
from seven19_five_hull_guard import roots,P
from seven19_expand_twofold import extreme
from seven19_c6_tail import cycles
from seven19_harmonic_budget import active,active_mass

@lru_cache(None)
def directions(d):
    a=[b[0]for b in blocks(d)]
    return tuple(d&CUT[e]for e in combinations(a,2))

@lru_cache(None)
def potential(lo):
    R=roots()
    for d,v in zip(P,lo):
        if v:R=R[(R//d)%3>=v]
    A=np.array([(R//d)%3 for d in P],dtype='i2').T
    return A

def choose(d,B,F,minimum_cuts,ban=(),cold=False):
    C=directions(d);assert len(C)==15
    M={a:i for i,a in enumerate(C)}
    v=[h&d for h in B];assert v.count(0)==2
    old=tuple(v.count(c)for c in C)
    if sum(old)>=minimum_cuts:
        return None
    H=maximal_sources(d)
    if cold:
        from seven19_twofold_sources import chart
        p=blocks(d);(e,f)=[tuple(sorted((b[0],k)))for b in p for k in b[1:]]
        Q,D,Z=chart(e,f);assert d==D
        assert {h for h in H if extreme(h)}=={h for h in Q if extreme(h)}
    L=19-len(B);a,U=active(B,L)
    menu=[[]for _ in C]
    for h in H:
        if h in ban or not extreme(h) or active_mass(h,U)<a or not all(h&f for f in F):
            continue
        menu[M[h&d]].append(h)
    upper=np.array([2 if z else v for z,v in zip(menu,old)],dtype='i2')
    W=potential(old);W=W[np.all(W<=upper,axis=1)&(W.sum(axis=1)>=minimum_cuts)&(W.sum(axis=1)<=L+sum(old))]
    if not len(W):
        return 0,0,d,[]
    D=W-np.array(old,dtype='i2');assert np.min(D)>=0 and np.min(D.sum(axis=1))>0
    # Find a smallest-cost exact hitting set for these 15-direction
    # difference supports. A single forced direction is often sufficient.
    supp=sorted({int(x)for x in (D>0)@np.array([1<<k for k in range(15)],dtype='i4')})
    C0=[len(a)for a in menu];H0=[0]*(1<<15)
    for m in range(1,1<<15):
        a0=m&-m
        H0[m]=H0[m^a0]+C0[a0.bit_length()-1]
    # A set J fails iff it lives in the complement of some possible support.
    V=np.zeros(1<<15,dtype=bool);mask=(1<<15)-1;V[[mask^s for s in supp]]=True
    for i in range(15):
        a0=1<<i;p=V.reshape(-1,2,a0);p[:,0]|=p[:,1]
    j=min(np.flatnonzero(~V),key=lambda k:(H0[k],int(k)))
    assert all(s&j for s in supp)
    sel=[i for i in range(15)if j>>i&1]
    q=int(D[:,sel].sum(axis=1).min())
    assert q>0
    H1=sorted({x for k in sel for x in menu[k]})
    return len(H1),-q,d,H1

if __name__=='__main__':
    for p in sys.argv[1:]:
        C=Counter()
        for name in sorted(Path(p).glob('*.json'))[:72]:
            z=json.loads(name.read_text());g=z['g'];G=tuple(e for i,e in enumerate(E)if g>>i&1)
            A=cycles(G);assert len(A)==1
            d=next(iter(A));S=[int(x)for x in z['H']];B=[CUT[e]for e in G]+S;F=oracle(B,G)|{cube^h for h in CUT.values()}
            k=choose(d,B,F,8,(),True);C['total']+=1
            if not k:continue
            C['candidate menus']+=1
            C['maximal lifts']+=sum(1 for h in maximal_sources(d) if extreme(h) and all(h&v for v in F))
            C['new max order']+=k[0]
            C['direct contradiction']+=not k[0]
        print(p,dict(C),flush=True)
