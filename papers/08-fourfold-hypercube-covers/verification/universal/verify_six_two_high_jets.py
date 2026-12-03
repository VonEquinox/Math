"""Coefficientwise independent replay of the three mod-8 jets in §122.
A randomized regression (fixed seed), not the mathematical all-dimensional proof.
"""
from random import Random
from sympy import Poly, symbols, QQ
from itertools import combinations
xs=symbols('x y z')
r=Random(86127)
def poly(expr=0): return Poly(expr,*xs,domain=QQ)
def lin(): return poly(sum(r.randrange(-7,8)*x for x in xs))
def A(f,p):return Poly.from_dict({tuple(i*p for i in t):c for t,c in f.terms()},xs,domain=QQ)
def jet(rows,h1):
    h2,h3=lin()*lin(),lin()*lin()*lin()
    l1=-sum(rows,poly())
    l2=-sum((A(v,2) for v in rows),poly())+sum((u*v for u,v in combinations(rows,2)),poly())
    l3=-2*sum((A(v,3) for v in rows),poly())+sum((A(u,2)*v for i,u in enumerate(rows) for j,v in enumerate(rows) if i!=j),poly())-sum((u*v*w for u,v,w in combinations(rows,3)),poly())
    return 4*(h3+h2*l1+h1*l2+l3)
def half(f):return f.mul_ground(QQ(1,2))
def check(result,expected):
    assert all(c.q==1 and c.p%2==0 for c in (result-expected).coeffs()),(result-expected).terms()
for run in range(16):
    U,V,W,Z,D,P,Q,M,T=[lin() for _ in range(9)]
    X=half(half(U)); up=A(U,2)
    dp=half(U*U+up);dm=half(U*U-up)
    # c=-1
    h=Q+M+2*U+4*T
    E2,E3=h-D-M,h-D-Q
    rows=[X,D-X,half(V),Q-half(V),half(W),M-half(W)]
    check(jet(rows,h),U*dp+U*U*(T+D)+U*D*D+V*V*E2+W*W*E3)
    # c=+1, four equal raw
    Ps=[lin() for _ in range(4)]; Ptot=sum(Ps,poly())
    lows=[half(V)+p for p in Ps]
    h=sum(lows,poly())+2*U+4*T
    check(jet([X,X+D]+lows,h),U*dp+U*U*(T+D)+U*D*D+U*(V*V+V*Ptot)+V*V*Ptot)
    # c=+1, three half-integral pair sums U/2+d_i
    F1,F2,F3=[half(U)+t for t in (D,Q,M)]
    h=F2+F3+4*T; E2,E3=h-F1-F3,h-F1-F2
    rows=[X,F1-X,half(V),F2-half(V),half(W),F3-half(W)]
    expected=U*dm+U*U*(h+D+Q+M+T+D+V+W)+U*(D*D+V*V+W*W)+(V*V+U*V)*E2+(W*W+U*W)*E3
    check(jet(rows,h),expected)
print("PASS: 48 three-variable exact jets; all 10 cubic coefficients per jet agree modulo 2.")
