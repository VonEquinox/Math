r"""Integer pointwise exchange of selected noncuts into a banned cut graph.

For a prescribed cut multiset Q, C_j is the mask where Q has >=j hits. When
replacing two fixed rows by three cuts with one remaining free row, the
pointwise remaining capacity is (C1\support2) | (C2\hits2) | C3.
The exchange only uses pointwise domination, not an equality of traces.
"""
from functools import lru_cache
from itertools import combinations,combinations_with_replacement
from pathlib import Path
from collections import Counter
import json,sys
from seven19_seed_price_replay import E,CUT,cube
from seven19_promotion_tree import orbit

LAST8=206598145

@lru_cache(None)
def choices(g,k,no8=False):
    p=g.bit_count()
    assert p in (6,7,8) and k in (2,3)
    assert LAST8.bit_count()==8
    out=[]
    for ids in combinations_with_replacement(range(28),k):
        z=sum(1<<i for i in set(ids))
        if p==6 and k==2 and not no8 and z.bit_count()==2 and not g&z and (g|z) in orbit(LAST8):
            continue
        # Repeated cut always forbidden; total >8 always forbidden; p6+2
        # without repeats can only have the unique remaining 8-cut graph.
        u,v,*w=[CUT[E[i]]for i in ids]
        b=(u|v,u&v)if k==2 else(u|v|w[0],(u&v)|(u&w[0])|(v&w[0]),u&v&w[0])
        out.append(b)
    return tuple(set(out))

@lru_cache(None)
def two(g,h,no8=False):
    return tuple(u^(h&(u^v))for u,v in choices(g,2,no8)if h&u==h)

@lru_cache(maxsize=5000)
def three(g,h,k):
    a=h|k;b=h&k
    return tuple((u&~a)|(v&~b)|w for u,v,w in choices(g,3)if a&u==a and b&v==b)

def guard(g,S,level=2,no8=False):
    assert level in (2,3)
    S=tuple(S);F=set()
    for i,h in enumerate(S):
        A=two(g,h,no8)
        if any(k&u==k for j,k in enumerate(S)if j!=i for u in A):
            return ('two actual noncuts can be replaced by forbidden cuts',i),F
        F.update(cube^u for u in A)
    if level==3:
        for i,j in combinations(range(len(S)),2):
            h,k=sorted((S[i],S[j]));A=three(g,h,k)
            if any(z&u==z for t,z in enumerate(S)if t not in (i,j)for u in A):
                return ('three actual noncuts can be replaced by forbidden cuts',i,j),F
            F.update(cube^u for u in A)
    R=[]
    for u in sorted(F,key=lambda v:(v.bit_count(),v)):
        if not any(v&u==v for v in R):
            R.append(u)
    return None,set(R)

def test(p):
    from seven19_ad_disjoint import catalogue,state
    a,d,ww=catalogue()
    X=[(h,k)for h in a for k in d if a[h]==d[k]]
    for g in p:
        assert all(guard(g,(a,b),2)[0] for a,b in X)
    print('PASS A/D domination captured by true cut-list exchange in',len(p),'graph types',flush=True)

if __name__=='__main__':
    p=Path(sys.argv[1]);cl=Path(sys.argv[2]);J=json.loads(cl.read_text())
    r={g for g,n,_ in (map(int,l.split())for l in p.read_text().splitlines())if n>=6 and g not in J['closed']}
    assert {g for g in r if g.bit_count()==8}=={LAST8}
    test(sorted(r))
    for pp in sys.argv[3:]:
        C=Counter();files=sorted(Path(pp).glob('*.json'))[:120]
        for q in files:
            z=json.loads(q.read_text());g=z['g'];h=[int(v)for v in z['H']]
            r2,F2=guard(g,h,2);r3,F3=guard(g,h,3)
            C['total']+=1
            C['bans pair']+=len(F2);C['bans triple']+=len(F3)
            C['direct pair']+=bool(r2);C['direct triple']+=bool(r3)
        print(Path(pp).name,dict(C),flush=True)
