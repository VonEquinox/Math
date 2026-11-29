"""Upper-capacity census for 11 source slots with exactly two collinear projective triples.

Only signs within the two triples matter, normalized separately by flipping the
positive-dependence orientation. Triples cannot overlap in two directions
without belonging to the same line and generating four collinear triples.
The test isn't a source-realization proof. It imposes the known at-most-six
slot restriction on any plane in the 3D quotient, including zero slots.
"""
from itertools import combinations_with_replacement, product
def possible(m,z,common):
    triples=((0,1,2),(0,3,4) if common else (3,4,5))
    result=set()
    if 11-z<m:
        return result
    for extras in combinations_with_replacement(range(m),11-z-m):
        sizes=[1+extras.count(i) for i in range(m)]
        if any(z+sum(sizes[i] for i in T)>6 for T in triples):
            continue
        for p in product(*(range(x+1) for x in sizes)):
            q=[x-y for x,y in zip(sizes,p)]
            shorter=z+sum(x*y for x,y in zip(p,q))
            t=tuple(sorted(p[a]*p[b]*p[c]+q[a]*q[b]*q[c] for a,b,c in triples))
            if shorter+sum(t)>=10:
                result.add((shorter,t))
    return result
expected={(7,0,False):{(0,(2,8)),(1,(1,8))},
          (7,0,True):{(0,(2,8)),(0,(4,6)),(0,(4,8)),(0,(6,6)),(1,(2,8)),(1,(3,6)),(2,(4,4)),(4,(3,3))},
          (8,0,True):{(0,(2,8))}}
if __name__=='__main__':
    for m in range(7,12):
        for z in (0,1):
            for common in (False,True):
                got=possible(m,z,common)
                assert got==expected.get((m,z,common),set())
                if got:
                    print(m,z,common,sorted(got))
    print("PASS all two-collinear-triple capacity cases")
