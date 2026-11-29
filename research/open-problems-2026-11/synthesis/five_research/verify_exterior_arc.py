"""Verify finite screen candidates by exact cyclotomic remainders.

To regenerate: c++ -O3 -std=c++17 exterior_arc_screen.cpp -o /tmp/ext
/tmp/ext 420 480 504 540 600 630 720 840 1260 2520 >exterior_arc_candidates.txt
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import permutations
from pathlib import Path
from sympy import Poly, ZZ, cyclotomic_poly, symbols

x=symbols('x')
 
@cache
def cyclo(n):
    return Poly(cyclotomic_poly(n,x),x,domain=ZZ)


def determinant(n, chords):
    coeff={}
    for perm in permutations(range(3)):
        sign=(-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))
        base=sum(chords[perm[1]])
        for e in chords[perm[2]]:
            d=(base+e)%n
            coeff[(d,)]=coeff.get((d,),0)+sign
    return Poly.from_dict(coeff,x,domain=ZZ)


raw=(Path(__file__).with_name('exterior_arc_candidates.txt')).read_text().splitlines()
passing=[]
for row in raw:
    n,*indices=map(int,row.split())
    assert len(indices)==8 and len(set(indices))==8 and min(indices)==0 and 30*max(indices)<=11*n
    chords=list(zip(indices[::2],indices[1::2]))
    q=[sum(ab)%n for ab in chords]
    assert len(set(q))==4
    order=sorted((v,k) for k,ab in enumerate(chords) for v in ab)
    j=next(i for i in range(1,8) if order[i][1]==order[0][1])
    assert j%2 and all(order[i][1]==order[(j-i)%8][1] for i in range(8))
    phi=cyclo(n)
    if any(not determinant(n,[*chords[:2],chords[k]]).rem(phi).is_zero for k in (2,3)):
        continue
    passing.append((n, tuple(chords),Fraction(max(indices),n)))
best=min(v[2] for v in passing)
assert best==Fraction(11,30)
assert (30,((0,4),(2,3),(7,11),(8,9)),best) in passing or any(
    n==30 and set(c)=={(0,4),(2,3),(7,11),(8,9)} for n,c,_ in passing
)
print('RAW:',len(raw),'EXACT:',len(passing),'MIN:',best,'TRUE COUNTS BY ORDER:',sorted(Counter(p[0] for p in passing).items()))

# A nonaxial exterior concurrence, deliberately outside the finite screen arc.
N=60
C=[(0,11),(3,10),(16,28),(19,21)]
phi=cyclo(N)
assert all(determinant(N,[*C[:2],C[k]]).rem(phi).is_zero for k in (2,3))
a,b=[sum(x**e for e in c) for c in C[:2]]
r,s=[x**sum(c) for c in C[:2]]
u,v=s*a-r*b,b-a
assert not Poly(v,x,domain=ZZ).rem(phi).is_zero
assert all(not Poly(u-x**k*v,x,domain=ZZ).rem(phi).is_zero for k in range(N))
print('Exact nonaxial exterior example verified for N=60, span 28/60')
