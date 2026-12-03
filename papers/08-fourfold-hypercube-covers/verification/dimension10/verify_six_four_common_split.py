"""Check §128's two numerator identities in F2[x,y,z]/(A²), including e3 and physical powers. Fixed-seed tests are secondary to the proof."""
from random import Random
from itertools import combinations
from sympy import Poly,symbols,QQ
xs=symbols('x y z'); rnd=Random(5613380)
def q(f=0):return Poly(f,*xs,domain=QQ)
def lin():return q(sum(rnd.randrange(-9,10)*x for x in xs))
def A(f,p):return Poly.from_dict({tuple(i*p for i in t):c for t,c in f.terms()},xs,domain=QQ)
def half(f):return f.mul_ground(QQ(1,2))
def mod2(f):
    assert all(c.q==1 for c in f.coeffs()),f
    return Poly.from_dict({t:int(c)%2 for t,c in f.terms()},xs,modulus=2)
def jet(rows,h1):
    h2,h3=lin()*lin(),lin()*lin()*lin(); e2=sum((u*v for u,v in combinations(rows,2)),q())
    l1=-sum(rows,q());l2=-sum((A(v,2) for v in rows),q())+e2
    l3=-2*sum((A(v,3) for v in rows),q())+sum((A(u,2)*v for i,u in enumerate(rows) for j,v in enumerate(rows) if i!=j),q())-sum((u*v*w for u,v,w in combinations(rows,3)),q())
    return 4*(h3+h2*l1+h1*l2+l3)
for rep in range(28):
    U,P,W,D1,D3,H1,Q=[lin() for i in range(7)];
    if mod2(U).is_zero:U+=q(xs[0]);
    V=U+2*P; X=half(half(U)); Y=half(half(V)); T=half(W)
    for a in (0,1):
        F1=a*half(U)+D1; J=a*half(U)+D3
        F2=2*(H1-J)-2*a*U-4*Q-F1
        E2=H1-F1-J
        diff=jet([X,F1-X,Y,F2-Y,T,J-T],H1)-(P*P+(1-a)*U*P)*(E2+(1-a)*U)-(W*W+a*U*W)*H1
        rem=mod2(diff).rem(mod2(U)*mod2(U));assert rem.is_zero,(rep,a,rem)
print('PASS: 56 full exact 3-variable cubic jets agree modulo (2,A²); every coefficient processed.')
