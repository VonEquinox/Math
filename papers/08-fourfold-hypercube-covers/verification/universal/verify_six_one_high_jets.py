"""Independent coefficientwise checks of the integral expressions in §120.
Tests ten deterministic independent triples of integral variables. Not the proof.
"""
from itertools import combinations
from random import Random
from sympy import Poly,symbols
z=symbols('x y z')
rng=Random(20261128)
def row():return sum(rng.randrange(-5,6)*x for x in z)
def sub(f,j):return f.xreplace({x:x**j for x in z})
def even(f):return all(a%2==0 for a in Poly(f,*z).coeffs())
for i in range(10):
    X,Y=row(),row()
    P=[row() for _ in range(4)]
    V=[X+2*t for t in P]+[Y]
    p=row(); H2=sum(row()*row() for _ in range(2));H3=row()*row()*row()
    # common denominators: [2]*4,[3]*8
    f1=-sum(V)
    f2=-2*sum(sub(v,2) for v in V)+sum(v*w for v,w in combinations(V,2))
    f3=-8*sum(sub(v,3) for v in V)+2*sum(sub(v,2)*w for j,v in enumerate(V) for l,w in enumerate(V) if j!=l)-sum(v*w*t for v,w,t in combinations(V,3))
    j2=(f2+2*p*f1+4*H2).expand()
    j3=(f3+2*p*f2+4*H2*f1+8*H3).expand()
    assert even(j2) and even(j3)
    assert even(j2/2-X**2-(X+Y)*sum(P)-p*Y-Y**2)
    assert even(j3/2-X**2*Y-X*(X+Y)*sum(P))
print("PASS: 10 deterministic integral 3-variable expansions, read all cubic coefficients.")
