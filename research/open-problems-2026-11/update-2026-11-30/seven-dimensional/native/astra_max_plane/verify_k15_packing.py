"""Check every quartic packing atom individually against its 63 original incidence rows.
The y -> z orientation-independence check uses raw (not packed) labels.
"""
from collections import Counter
from itertools import combinations
from random import Random
from verify_k22_signatures import comp
I=frozenset(range(7))
def subs(r):return tuple(frozenset(a) for a in combinations(I,r))
rows=sum((subs(r) for r in [1,2,3]),())
wedges=subs(2);tri=subs(3)
counts=Counter();all41={}
for b in comp(5,7):
    typ=tuple(sorted((v for v in b if v),reverse=True))
    if typ not in ((4,1),(2,2,1)):continue
    countsb=Counter(b);i=b.index(1)
    h=[s for s in rows if sum(b[k] for k in s)==len(s)-1]
    def F(A):return sum(1-2*(len(s&A)%2) for s in h)
    if typ==(4,1):
        j=b.index(4);all41[i,j]=([F(I-R) for R in tri],[F(e) for e in wedges])
        for e in wedges:
            assert F(e)==2*int(i not in e)+4*int(i not in e and j in e)
        for R in tri:
            assert F(I-R)==-2*int(i in R)-4*int(i in R and j in R)
    else:
        P={k for k in I if b[k]==2}
        for R in tri:assert F(I-R)==4*int(i in R)-8*int(i in R and len(P&R)==1)
    counts[typ]+=1
rng=Random(287)
for k in range(200):
    C=Counter(rng.choice(tuple(all41)) for _ in range(k%25))
    out=Counter();deg=Counter();E=Counter()
    for (i,j),v in C.items():out[i]+=v;deg[i]+=v;deg[j]+=v;E[frozenset((i,j))]+=v
    for z,R in enumerate(tri):
        assert sum(v*all41[x][0][z] for x,v in C.items())==-2*sum(out[i] for i in R)-4*sum(v for e,v in E.items() if e<=R)
    for z,e in enumerate(wedges):
        i,j=e
        assert sum(v*all41[x][1][z] for x,v in C.items())==2*(sum(C.values())-out[i]-out[j])+4*(deg[i]-out[i]+deg[j]-out[j]-E[e])
assert counts=={(4,1):42,(2,2,1):105}
print('k15 quartic atoms: 42 directed 41, 105 centered 221; 200 whole multigraph orientation and F2+F4 identities PASS.')
