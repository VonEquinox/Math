"""Finite variant-independent regression of exact true-pivot §135 eq. (1).
All operations in Q then coefficientwise modulo 2, fixed seed; not a substitute for proof."""
from random import Random
from itertools import combinations
from sympy import Poly, symbols,QQ
X=symbols('t x y z'); Y=X[1:]; rnd=Random(194077)
def q(f=0):return Poly(f,*X,domain=QQ)
def c(f=0):return Poly(f,*Y,domain=QQ)
def lin():return q(sum(rnd.randrange(-3,4)*x for x in X))
def A(f,deg):return Poly.from_dict({tuple(i*deg for i in t):v for t,v in f.terms()},X,domain=QQ)
def half(f):return f.mul_ground(QQ(1,2))
def j3(rows,h):
    h2,h3=lin()*lin(),lin()*lin()*lin()
    l1=-sum(rows,q()); l2=-sum((A(i,2) for i in rows),q())+sum((i*j for i,j in combinations(rows,2)),q())
    l3=-2*sum((A(i,3) for i in rows),q())+sum((A(i,2)*j for h,i in enumerate(rows) for k,j in enumerate(rows) if h!=k),q())-sum((i*j*k for i,j,k in combinations(rows,3)),q())
    return h3+h2*l1+h*l2+l3
for test in range(5):
    B=c(sum(rnd.randrange(-3,4)*x for x in Y));U=q(X[0]+B.as_expr());P=q(X[1])+2*lin();V=U+2*P
    cache={}
    def proj(f):
        if f in cache:return cache[f]
        out=c()
        for (h,i,j,k),z in f.terms():out+=(-B)**h*c(Y[0]**i*Y[1]**j*Y[2]**k).mul_ground(z)
        cache[f]=out;return out
    for kind,tau,b in [('ind',0,0),('ind',1,0),('dep',0,0),('dep',0,1),('dep',1,0),('dep',1,1),('zero',0,1)]:
        M= {'ind': q(X[2])+2*lin(),'dep':P+b*U+2*lin(),'zero':U+2*lin()}[kind]
        hp=(2 if kind=='ind' else 1)*lin();d1=lin();d3=d1+2*lin() if kind=='dep' else hp-d1-U+2*lin()
        F1=tau*half(U)+d1;J=tau*half(U)+d3
        F2=2*(hp-J)-2*tau*U-4*lin()-F1
        E2=hp-F1-J; E3=hp-F1-F2
        xx,yy,ll=half(half(U)),half(half(V)),half(M)
        left=2*proj(j3([xx,F1-xx,yy,F2-yy,ll,J-ll],hp))
        P0,W0=proj(P),proj(M);f,r=proj(F1),proj(J);Q=half(proj(A(U,2)));b2,b3=proj(E2),proj(E3)
        Xi=half(proj(P*P*E2+M*M*E3));rhs=Xi+f*P0*b2+r*W0*b3+P0*(Q+P0*P0)+W0**3+f*Q+f*(Q+P0**2)+r*W0**2+(tau*Q+f**2)*P0+(tau*Q+r**2)*W0
        assert all(a.q==1 and int(a)%2==0 for a in (left-rhs).coeffs()),(kind,tau,b,left-rhs)
print('PASS: 35 exact 4→3 variable true-pivot identities; all cubic coefficients read separately.')
