"""Exact independent enumeration and coloring certificate for T_disk(3) <= 20."""
from itertools import product, combinations, permutations


WORDS=list(product(range(3),repeat=3))
ID={v:i for i,v in enumerate(WORDS)}
BITS=[1<<i for i in range(len(WORDS))]


def mask(vertices):
    return sum(BITS[ID[v]] for v in vertices)


def geom_tables():
    faces=[[mask(v for v in WORDS if v[a]==x) for x in range(3)] for a in range(3)]
    cubes=[]
    for omitted in WORDS:
        pairs=[tuple(x for x in range(3) if x!=o) for o in omitted]
        E=mask(v for v in product(*pairs)
               if sum(v[i]!=pairs[i][0] for i in range(3))%2==0)
        cubes.append((E,mask(product(*pairs))^E))
    return faces,cubes


def candidates(h, target, faces, cubes):
    out=set()
    for S in combinations(BITS,h):
        M=sum(S)
        if min(27-h-3*sum(not (M&F) for F in row) for row in faces)<target:
            continue
        if all(bool(M&c)==bool(M&d) for c,d in cubes):
            out.add(M)
    return out


def main():
    faces,cubes=geom_tables()
    assert not candidates(5,21,faces,cubes)
    needed=candidates(6,21,faces,cubes)
    H=[(0,2,2),(1,2,2),(2,0,0),(2,0,1),(2,1,0),(2,1,1)]
    perms=list(permutations(range(3)))
    orbit=set()
    for c,pa,pb,pc in product(perms,repeat=4):
        p=pa,pb,pc
        orbit.add(mask(tuple(p[i][v[c[i]]] for i in range(3)) for v in H))
    assert needed==orbit and len(orbit)==81

    # Nine vertices, with block offsets 0,3,6. Listed triples are the
    # complementary facets of strictly preserved original vertices.
    K={frozenset((a,3+b,6+c)) for a,b,c in WORDS if (a,b,c) not in H}
    genuine_edges={frozenset(p) for t in K for p in combinations(t,2)}
    within=[{frozenset(p) for p in combinations(range(i,i+3),2)} for i in (0,3,6)]
    assert len(genuine_edges)==27
    assert all(genuine_edges.isdisjoint(f) for f in within)
    ghosts={v:frozenset((v[0],3+v[1],6+v[2])) for v in H}
    colors=[
        {frozenset((0,2)), frozenset((1,2))}|{s for v,s in ghosts.items() if v[0]==2},
        within[1], within[2],
        {frozenset((0,1))}|{s for v,s in ghosts.items() if v[0]<2},
    ]
    assert len(set.union(*colors))==15
    assert set.union(*colors)==set.union(*within,set(ghosts.values()))
    assert all(x&y for c in colors for x,y in combinations(c,2))
    print("PASS: no 5-ghost disk support; all 81 six-ghost candidates form one orbit")
    print("PASS: 15 minimal nonfaces admit the claimed 4-color disjointness coloring")


if __name__=="__main__":
    main()
