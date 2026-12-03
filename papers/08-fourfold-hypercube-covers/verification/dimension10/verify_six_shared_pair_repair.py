"""Two TRUE odd pivots, evaluated over Q before reduction. Verifies every degree-3
coefficient for the damaged §123 subbranch, *not* any conclusion that it is closed."""
from random import Random
from itertools import combinations
from sympy import Poly, symbols, QQ
X=symbols('t u x y z');Y=X[2:];rnd=Random(8831091)
def q(f=0):return Poly(f,*X,domain=QQ)
def c(f=0):return Poly(f,*Y,domain=QQ)
def lin():return q(sum(rnd.randrange(-3,4)*x for x in X))
def A(f,d):return Poly.from_dict({tuple(d*i for i in v):a for v,a in f.terms()},X,domain=QQ)
def half(f):return f.mul_ground(QQ(1,2))
def j3(rows,h):
 l1=-sum(rows,q()); l2=-sum((A(r,2) for r in rows),q())+sum((r*s for r,s in combinations(rows,2)),q())
 l3=-2*sum((A(r,3) for r in rows),q())+sum((A(r,2)*s for i,r in enumerate(rows)for j,s in enumerate(rows)if i!=j),q())-sum((r*s*t for r,s,t in combinations(rows,3)),q())
 return lin()*lin()*lin()+lin()*lin()*l1+h*l2+l3
def even(f):return all(z.q==1 and not int(z)%2 for z in f.coeffs())
for case in range(14):
 B1=c(sum(rnd.randrange(-3,4)*x for x in Y));B2=c(sum(rnd.randrange(-3,4)*x for x in Y))
 U=q(X[0]+B1.as_expr());V=q(X[1]+B2.as_expr())
 def pr(f):
  o=c()
  for (i,j,k,l,m),v in f.terms():o+=(-B1)**i*(-B2)**j*c(Y[0]**k*Y[1]**l*Y[2]**m).mul_ground(v)
  return o
 J=half(U)+lin();M=lin();L=half(M);X0=half(half(U));Z=half(half(V))
 # First permit unrestricted p to test previous (scale 4) jet;
 # then require p restricted to the double pivot to be zero.
 for strong in (False,True):
  h=lin() if not strong else (case%2)*U+2*lin()
  E1=2*V+4*lin();E2=2*(U+V)+4*lin();F1=h-J-E2;F2=h-J-E1;E3=h-F1-F2
  jet=pr(j3([X0,F1-X0,Z,F2-Z,L,J-L],h))
  w=pr(M);j=pr(J);Q=half(pr(A(U,2)));R=half(pr(A(V,2)))
  assert even(4*jet-w*w*pr(h))
  if strong:
   S=half(pr(E3))
   assert even(2*jet-(j*(Q+R)+w*w*(S+w+j)+w*(Q+j*j)))
print('PASS: 28 rational double true-pivot jets 5→3 variables; first-bit and all applicable second-bit cubic coefficients verified.')
