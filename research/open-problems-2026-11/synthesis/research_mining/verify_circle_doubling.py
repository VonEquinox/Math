"""Exact rational arithmetic for the exhibited 8•2**s circle contacts.

The proof that the high-dimensional lift has the asserted face lattice is in
CAYLEY_BACHARACH_DEFORMED_PRODUCTS_ZH.md, not a conclusion of this script.
"""
from fractions import Fraction as F


def squared(p):
    return sum(x*x for x in p)


def base_points():
    X = [(F(1,2),-F(1,2),0), (F(5,8),-F(1,2),F(3,8)),
         (F(5,6),-F(1,2),F(2,3))]
    T = [(0,0,0), (0,1,0), (F(21,8),F(7,2),F(7,8))]
    U = [(h+F(1,4),x,y) for h,x,y in T]
    V = [(h-F(1,4),x,y) for h,x,y in X]
    p = []
    for a,x,y in U:
        for b,z,w in V:
            assert a>0 and b>0
            u,v = a/(a+b),b/(a+b)
            assert u+v==1 and u/a==v/b
            p.append((u*x/a+v*z/b,u*y/a+v*w/b))
    assert set(p[:-1]) == {(F(s),0) for s in (-1,1)} | {
        (F(s*4,5),F(3,5)) for s in (-1,1)} | {
        (F(s*3,5),F(4,5)) for s in (-1,1)} | {
        (F(24,25),F(7,25)),(F(12,13),F(5,13))}
    assert squared(p[-1])<1
    return p


def double(points):
    # Choose the excluded angle by using a rational rotation.
    for n in range(len(points)+1):
        a,b=F(1-n*n,1+n*n),F(2*n,1+n*n)
        rotated=[(a*x-b*y,b*x+a*y) for x,y in points]
        if (-1,0) not in rotated:
            break
    else:
        raise ValueError("too many forbidden directions")
    # Disk boost with a rational t and rational sqrt(1-t*t).
    bound=-min(x for x,y in rotated)
    n=2
    while F(n*n-1,n*n+1) <= bound:
        n*=2
    t,v=F(n*n-1,n*n+1),F(2*n,n*n+1)
    assert v*v+t*t==1
    out=[]
    for x,y in rotated:
        assert 1+t*x>0
        px,py=(x+t)/(1+t*x),v*y/(1+t*x)
        assert px>0 and squared((px,py))<=1
        out.extend(((px,py),(-px,py)))
    return out


if __name__ == "__main__":
    pts=base_points()
    for s in range(5):
        assert len(pts)==9*2**s
        assert len(set(p for p in pts if squared(p)==1))==8*2**s
        assert sum(squared(p)<1 for p in pts)==2**s
        print(f"s={s}: {8*2**s} distinct contacts, {2**s} interior points")
        if s<4:
            pts=double(pts)
