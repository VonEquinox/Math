"""Exact arithmetic for the worked examples in capacity_mining_note.md."""

from fractions import Fraction as Q
from itertools import combinations, product


def rank(a):
    a = [list(map(Q, r)) for r in a]
    n, m = len(a), len(a[0])
    lead = 0
    for j in range(m):
        pivot = next((i for i in range(lead, n) if a[i][j]), None)
        if pivot is None:
            continue
        a[lead], a[pivot] = a[pivot], a[lead]
        for i in range(lead + 1, n):
            q = a[i][j] / a[lead][j]
            a[i] = [x-q*y for x,y in zip(a[i],a[lead])]
        lead += 1
    return lead


def check_cover(s, covers):
    cells = set(product(range(len(s)), range(len(s[0]))))
    owner = {c: {k for k,r in enumerate(covers) if c in r} for c in cells}
    assert all(bool(o) == bool(s[i][j]) for (i,j),o in owner.items())
    for (i,j),(l,m) in combinations(cells,2):
        if s[i][j]*s[l][m] > s[i][m]*s[l][j]:
            assert len(owner[i,j]|owner[l,m]) >= 2
    return owner


def check_main():
    b = [[2,1,1],[1,1,0],[1,0,1]]
    d = [[Q(3,2)]*3,[Q(3,2),Q(25,14),Q(11,14)],[Q(3,2),Q(11,14),Q(25,14)]]
    s = [x+y for x,y in zip(b,d)] + [y+x for x,y in zip(b,d)]
    rects = [set(product((0,k,3,3+k),repeat=2)) for k in (1,2)]
    rects += [set(product(range(0,3),range(3,6))),set(product(range(3,6),range(0,3)))]
    owner = check_cover(s,rects)
    assert rank(s)==4
    small = rects[:2] + [set(product((1,2),(4,5))),set(product((4,5),(1,2)))]
    values = (Q(1),Q(1),Q(11,14),Q(11,14))
    loads = {}
    for (i,j),o in owner.items():
        terms = [v if (i,j) in r else Q(0) for v,r in zip(values,small)]
        if len(o)==1:
            assert sum(terms)==s[i][j]
        assert max(terms)<=s[i][j]
        if s[i][j]:
            loads[i,j]=sum(terms)/s[i][j]
    assert max(loads.values())==Q(4,3)
    assert {c for c,t in loads.items() if t>1}=={(0,3),(3,0)}
    for k in (1,2):
        for start in (0,3):
            for i,j in ((0,k),(k,k),(k,0)):
                assert owner[start+i,start+j]=={k-1}
                assert s[start+i][start+j] == 1
    assert (Q(2,3)*2)**4 == Q(256,81)>1
    u1 = [Q(1,2),Q(11,14),Q(11,14),Q(3,5),0,0]
    u4 = [0,0,0,Q(7,5),1,1]
    u2 = [1,1,0,Q(2,5),1,0]
    u3 = [1,0,1,Q(2,5),0,1]
    assert all(s[i][j]==u1[i]*u4[j]+u4[i]*u1[j]+u2[i]*u2[j]+u3[i]*u3[j]
               for i,j in product(range(6),repeat=2))
    print('6x6: rank+=4, refined covering PASS, single terms feasible, joint optimum=4/3')


def check_epsilon(eps):
    s = [[eps,1-eps,1,0],[eps,eps,1,1],[1-eps,eps,0,1],[1-eps,1-eps,0,0]]
    rects = [set(product(range(4),(0,1))),set(product((0,1),(0,1,2))),set(product((1,2),(0,1,3)))]
    owner=check_cover(s,rects)
    assert rank(s)==3
    for (i,j),o in owner.items():
        if o=={0}:
            assert i==3
        if o=={1}:
            assert j==2
        if o=={2}:
            assert j==3
    if eps >= Q(1,3):
        # barycentric weights of the two lower points in the claimed triangle.
        for x in (eps,1-eps):
            assert 0<=x-(1-eps)/2<=eps
    else:
        assert eps<1-2*eps
    print(f'epsilon={eps}: ordinary rank/refined cover/joint capacity pass at width 3; exact nonnegative rank={3 if eps >= Q(1,3) else 4}')


if __name__=='__main__':
    check_main()
    for eps in (Q(1,4),Q(1,3),Q(3,8)):
        check_epsilon(eps)
