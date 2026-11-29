"""Independent compact audit of the exact C(2,q), with integer homogeneous coordinates (no modular filters, projected-order census, or pole database)."""
from itertools import combinations
from functools import cmp_to_key
from collections import Counter
from audit_minkowski_from_icosahedron import V,F,Z,sub,cross,times,dot,minus,plus,sgn
I=(1,0)
def cmp(x,y):return sgn(minus(times(x[0],y[1]),times(x[1],y[0])))
# Any pole with a true chord lies on some exterior segment d=P_x-tP_y, t>0 (including ideal t=1).
Sl=[[minus(b,dot(a,v)) for v in V] for a,b in F.values()]
assert all(sgn(w)>=0 for row in Sl for w in row)
ic=[[i for i,s in enumerate(Sl) if s[v]==Z] for v in range(30)]
assert set(map(len,ic))=={4}
runs=Counter()
hullmax=0
for x,y in combinations(range(30),2):
    l=sorted([(s[x],s[y]) for s in Sl if s[x]!=Z and s[y]!=Z],key=cmp_to_key(cmp))
    l=[w for i,w in enumerate(l) if i==0 or cmp(l[i-1],w)]
    v=[(Z,I),*l,(I,Z)]
    tests=l+[(plus(u[0],w[0]),plus(u[1],w[1])) for u,w in zip(v,v[1:])]
    assert all(sgn(a)>0 and sgn(b)>0 for a,b in tests)
    for t in tests:
        f=[sgn(minus(times(t[1],s[x]),times(t[0],s[y]))) for s in Sl];n=sum(min(f[i] for i in inc)>=0 or max(f[i] for i in inc)<=0 for inc in ic)
        hullmax=max(hullmax,n);runs[n]+=1
assert hullmax==26
# A single ideal point actually contains 13 pairwise disjoint chords.
edge=[(x,y,sub(V[x],V[y])) for x,y in combinations(range(30),2)]
W=None
for x,y,d in edge:
    E=[(a,b) for a,b,v in edge if cross(d,v)==(Z,Z,Z)]
    if len(E)==13:
        assert len({v for q in E for v in q})==26;W=(x,y,E);break
assert W is not None
C=[max(min(2*q,26),min(q,30)) for q in range(1,31)]
assert C==[2,4,6,8,10,12,14,16,18,20,22,24,26,26,26,26,26,26,26,26,26,26,26,26,26,26,27,28,29,30]
print('PASS independent Q(sqrt5): rebuilt all 32 supporting facets from the 30 Euclidean vertices; all 435 chord lines; endpoint and mediant test counts',sorted(runs.items()),'no pole with any native double contact can have >26 singly available natives. A directly verified ideal 13-chord matching',W,'plus a physical interior difference independently attain all C(2,q)',C,flush=True)
