"""Literal A/D cut replacement proved in SEVEN19_NO_MATCHED_AD_ZH.md."""
from itertools import combinations
from functools import lru_cache
from seven19_seed_price_replay import E,CUT

@lru_cache(None)
def catalogue():
    A={};D={};W={}
    for T in combinations(range(8),4):
        z=sum(1<<i for i in T)
        d=sum(1<<s for s in range(1,128)if (s&z).bit_count()==2)
        D[d]=T
        v=set()
        for j in T:
            p=z^(1<<j)
            a=sum(1<<s for s in range(1,128)if (s&p).bit_count()-(s>>j&1)==1)
            A[a]=T;v.add(a)
        W[T]=(d,frozenset(v))
    assert len(A)==280 and len(D)==70 and not set(A)&set(D)
    return A,D,W

def state(S):
    A,D,W=catalogue()
    aa={A[h]for h in S if h in A};dd={D[h]for h in S if h in D}
    if aa&dd:return None
    return frozenset({W[t][0]for t in aa}|{h for t in dd for h in W[t][1]})

if __name__=='__main__':
    A,D,W=catalogue()
    for T,(d,V)in W.items():
        for z in T:
            P=tuple(j for j in T if j!=z)
            w=sum(1<<i for i in P)
            a=sum(1<<s for s in range(1,128)if (s&w).bit_count()-(s>>z&1)==1)
            assert a in V and not(a&d)
            s=a|d
            for e,f in combinations(list(combinations(P,2)),2):
                assert not s&~(CUT[e]|CUT[f])
            assert all((s>>k&1)*2==sum(CUT[e]>>k&1 for e in combinations(P,2)) for k in range(1,128))
    print('PASS native A/D identity and all three cut replacements for 280 pairs')
