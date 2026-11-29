"""Joint first-fold capacity from compatible double-responding physical rows.

Mark exactly r_e suppliers in each projected cut direction of a real cover;
two-mark rows form an edge b-matching. Unlike the simpler occupancy bound,
retain the actual two output cut labels and reject incompatibility of two
actual source rows in every known low-dimensional quotient.
"""
from functools import lru_cache
from itertools import combinations
from math import comb
from pathlib import Path
import json,sys
from seven19_seed_price_replay import E,CUT,cube,oracle
from seven19_grid_twofold_checker import maskclass,maximal_sources
from seven19_trigger_sources import gen
from seven19_expand_twofold import extreme
from seven19_direct_fold_conflict import reject
from seven19_transfer_hull_filter import guard
from seven19_harmonic_budget import mass

@lru_cache(None)
def ingredients(G):
    return gen(G)[1], tuple(cube^CUT[e] for e in G)

def bound(G,S,F=(),floor=0,cold=False,full=True):
    G=tuple(G);S=tuple(S);B=tuple(CUT[e]for e in G)+S
    H,D=ingredients(G);C=[maskclass(d)for d in D]
    r=tuple(max(0,7-sum((h&d)in c for h in B))for d,c in zip(D,C))
    F=set(F) | oracle(B,G) | {cube^h for h in CUT.values()}
    def create(rows):
        P={}
        for h in rows:
            if (h in S or mass(h)<floor or not all(h&f for f in F) or not extreme(h)): continue
            R=tuple(j for j,(d,c) in enumerate(zip(D,C)) if r[j] and (h&d) in c)
            assert len(R)<=2
            if R:P[h]=R
        return P
    V=create(H)
    if cold:
        assert V==create(set().union(*(maximal_sources(d)for i,d in enumerate(D)if r[i])))
    A=sorted(h for h in V if len(V[h])==2)
    if not A:return sum(r),set(V),0
    N=len(A);hit=[0]*len(G);bad=[0]*N
    for i,h in enumerate(A):
        for j in V[h]:hit[j]|=1<<i
    for i,j in combinations(range(N),2):
        h,z=A[i],A[j]
        why=reject(G,B+(h,z))
        if full and not why:
            why,_=guard(G,S+(h,z),False,cold)
        if why:
            bad[i]|=1<<j
            bad[j]|=1<<i
    @lru_cache(None)
    def choose(n,rs,poss):
        if n==0:return True
        if n>poss.bit_count() or 2*n>sum(min(k,(poss&h).bit_count())for k,h in zip(rs,hit)):return False
        while poss:
            x=poss&-poss;poss^=x;i=x.bit_length()-1
            ns=list(rs);q=poss&~bad[i]
            for j in V[A[i]]:
                ns[j]-=1
                assert ns[j]>=0
                if not ns[j]:q&=~hit[j]
            if choose(n-1,tuple(ns),q):return True
        return False
    for n in range(min(N,sum(r)//2),-1,-1):
        if choose(n,r,(1<<N)-1):
            return sum(r)-n,set(V),sum(x.bit_count()for x in bad)//2
    assert False

if __name__=='__main__':
    from seven19_responder_matching import exact
    table,record=map(Path,sys.argv[1:3]);J=json.loads(record.read_text());Z=set(J['closed'])
    for line in table.read_text().splitlines():
        g,p,_=map(int,line.split())
        if p!=6 or g in Z:continue
        G=[e for j,e in enumerate(E)if g>>j&1]
        why,F=guard(G,[],False,True);assert not why
        x,o=exact(G,[],F|{cube^h for h in CUT.values()},0,True)
        y,v,c=bound(G,[],F,0,True)
        assert o==v and y>=x
        print(g,x,'->',y,len(v),c,flush=True)
