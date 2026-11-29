"""Exact verifier for two-node Hasse evaluation Smith factors.

The residue-tree calculation needs Python stdlib only. The independent
cross-check when run directly uses valuation-pivoted Smith elimination
modulo p to a power strictly greater than the determinant valuation.
"""
from collections import Counter, defaultdict
from itertools import accumulate
from math import comb


def valuation(a: int, p: int) -> int:
    assert a and p > 1
    v = 0
    while a % p == 0:
        v += 1
        a //= p
    return v


def residual_divisor(m: int, n: int, k: int, p: int, e: int, w: int = 1) -> int:
    assert m >= 1 and n >= 1 and 0 <= k <= n and e >= 0 and w >= 1
    h = min(m, n-k)
    forced_prefix = m-h
    size = m+k

    def tree(values, q, root=False):
        if len(values) == 1:
            b = values[0]
            return {1: -e*b} if b < forced_prefix else {0: 0, 1: -e*b}
        children = defaultdict(list)
        for b in values:
            children[b % q].append(b)
        # Unary nodes, when they occur, retain a collision cost of their own.
        out = {0: 0}
        for vals in children.values():
            child = tree(vals, q*p)
            updated = {}
            for u, x in out.items():
                for v, y in child.items():
                    if u+v <= m and (u+v not in updated or x+y < updated[u+v]):
                        updated[u+v] = x+y
            out = updated
        if not root:
            out = {i: val + w*comb(i, 2) for i, val in out.items()}
        return out

    constant = e*(m*k+comb(m, 2))
    q = p
    while q < m:
        constant -= w*sum(comb(count, 2) for count in Counter(i % q for i in range(m)).values())
        q *= p
    return constant + tree(range(size), p, root=True)[m]


def smith_valuations(m: int, n: int, p: int, e: int, w: int = 1):
    ds = [residual_divisor(m, n, k, p, e, w) for k in range(n+1)]
    return [0]*m + [y-x for x, y in zip(ds, ds[1:])]


def direct_local_smith(m, n, a, p):
    """Independent elimination on the literal Hasse matrix, not Toeplitz."""
    d=m+n
    mod=p**(m*n*valuation(a,p)+1)
    A=[[int(i==j) for j in range(d)] for i in range(m)]
    A += [[(comb(j,i)*pow(a,j-i,mod))%mod if j>=i else 0
           for j in range(d)] for i in range(n)]
    out=[]
    for i in range(d):
        v,r,c=min((valuation(A[r][c],p),r,c)
                  for r in range(i,d) for c in range(i,d) if A[r][c])
        A[i],A[r]=A[r],A[i]
        for row in A:
            row[i],row[c]=row[c],row[i]
        pivot=p**v
        inverse=pow(A[i][i]//pivot,-1,mod)
        A[i]=[(x*inverse)%mod for x in A[i]]
        for r in range(i+1,d):
            factor=A[r][i]//pivot
            for c in range(i+1,d):
                A[r][c]=(A[r][c]-factor*A[i][c])%mod
            A[r][i]=0
        out.append(v)
    assert out==sorted(out) and sum(out)==m*n*valuation(a,p)
    return out


def test():
    small = [(m,n,a) for m in range(1,9) for n in range(1,9)
             for a in (1,2,3,4,6,9,12,25)]
    special = [(27,27,3), (15,15,3), (16,16,16)]
    comps = 0
    for m,n,a in small+special:
        for p in (2,3,5):
            e=valuation(a,p)
            expected = direct_local_smith(m,n,a,p)
            actual = smith_valuations(m,n,p,e)
            assert actual == expected, (m,n,a,p,expected,actual)
            comps += 1
            if (m,n,a,p) == (2,4,2,2):
                assert actual == [0,0,0,0,4,4]
            if (m,n,a,p) == (27,27,3,3):
                assert list(accumulate(expected))[27+13-1] == 186
    closed = 0
    for p,t,w in ((2,1,1),(2,2,2),(2,3,1),(2,4,1),(3,1,2),(3,2,1),(3,3,1),(5,2,1)):
        L=p**t
        for e in (t*w,t*w+1):
            for k in range(L+1):
                expect = k*k*e+sum(w*min(k%q,q-k%q) for q in (p**l for l in range(1,t+1)))
                assert residual_divisor(L,L,k,p,e,w) == expect
                closed += 1
    print(f"PASS: {len(small)+len(special)} integer Hasse matrices, {comps} local comparisons, {closed} closed-form cases")
    print("m=2, n=4, a=2: full Smith diagonal = (1,1,1,1,16,16)")
    print("m=n=27, a=3, k=13: exact residual v_3(D_13)=186, rectangular candidate=187")


if __name__ == "__main__":
    test()
