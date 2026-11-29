"""Rebuild both cone factors directly from Cayley cubic, invert Hadamard coordinates, check
all special-point intersections and exhaust possible binary jet supports. Exact integers only."""
from itertools import combinations,product
from math import comb
import sympy as s
def cay(v):
 e1=sum(v);e2=sum(a*b for a,b in combinations(v,2));e3=sum(a*b*c for a,b,c in combinations(v,3))
 return e1**3-4*e1*e2+4*e3
def geo():
 x,y,z=s.symbols('x y z');p,A,B,C=s.symbols('p A B C',nonzero=True);one=s.Integer(1)
 # A,B,C are inverse odd coordinates on the shared plane, NOT the x,y,z macro labels.
 Q1=s.cancel(cay((x,y,y,z))/(x+z)); Q2=s.cancel(cay((x,x,y,z))/(y+z))
 assert s.expand(Q1-Q2.xreplace({x:y,y:x}))==0
 O=s.ones(4)-2*s.eye(4)
 E=s.Matrix([[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1],[1,1,1,1]])
 old=O.inv()*s.Matrix([1/A,1/B,1/B,1/C]);XX,YY,YY2,ZZ=old
 assert YY==YY2
 subs={x:XX,y:YY,z:ZZ}; L=A+2*B+C
 # Each original Q1 corresponds to exactly one power of the line L, independently of
 # the actual input polynomial and its possible multiplicity K. The factor connecting
 # first nonzero jets is a unit at every point about to be counted.
 factor=s.cancel(Q1.subs(subs)/L);assert factor==-1/(2*A*B*C)
 chart={A:1/p,B:one,C:-2-1/p}
 on=lambda expr:s.factor(expr.subs(subs).subs(chart))
 xx,qq=on(x),on(Q2);wn=[s.factor(v.subs(chart)) for v in E*s.Matrix([A,B,B,C])]
 assert all(s.cancel(v-u)==0 for v,u in zip(wn,[2*(p+1)/p,2*(p+1)/p,-4,0]))
 assert s.cancel(xx+(p*p-p-1)/(2*(2*p+1)))==0
 assert s.cancel(qq-5*(p-1)*(p+1)/(4*(2*p+1)))==0
 f=p*p-p-1; fixed=(p+1)*p*(2*p+1)
 assert s.gcd(f,f.diff(p))==1 and s.gcd(f*(p-1),fixed)==1 and s.gcd(f,p-1)==1
 for h in (f,p-1):
  for u in [*wn[:3],factor.subs(chart),chart[A],chart[B],chart[C]]:
   num,den=s.fraction(s.cancel(u))
   assert s.degree(s.gcd(num,h),p)==0 and s.degree(s.gcd(den,h),p)==0
 # A direct first-jet test on 100 polynomials with independently variable cone exponents,
 # checking that division removes only the chosen cone factor, not the other two obligations.
 X1=s.cancel(XX);Q2inv=s.cancel(Q2.subs(subs));q=s.symbols('ell')
 for j,k,t in product(range(4),range(5),range(5)):
  # P=Q1^j Q2^k x^t, substitute L=ell, divide by ell^j, then set ell=0.
  leading=s.factor(factor.subs(chart))**j*qq**k*xx**t
  num,den=s.fraction(s.cancel(leading)); target=f**t*(p-1)**k
  assert s.rem(num,target,p)==0 and s.degree(s.gcd(den,target),p)==0
 print('direct Cayley factors:',Q1,Q2)
 print('Q1 under inverse =',factor,'times L; other-sheet zeros:',xx,qq,'; even coordinates:',wn)
 print('100 independent cone/external exponents retained after taking the first nonzero jet.')
def binary():
 count=0
 for g in range(37):
  for b in range(g+1):
   cap=g-b
   for K in range(g+1):
    # Enumerate all 3-axis monomials at L-exponent K permitted by their three point orders.
    n=g-K;ex={i+j for i in range(min(n,cap)+1)for j in range(min(n-i,cap)+1)if 0<=n-i-j<=cap}
    lo=max(0,b-K);hi=min(n,2*cap)
    assert ex==set(range(lo,hi+1)) and (not ex or max(ex)-min(ex)<=2*g-3*b+K)
    count+=1
 print('complete integer binary-jet support checks',count)
if __name__=='__main__':geo();binary()
