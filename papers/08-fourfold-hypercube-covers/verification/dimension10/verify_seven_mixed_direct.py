"""Two independent exact computations on free formal O-linear forms; no geometry enumeration."""
import itertools,itertools as it
from fractions import Fraction as F
from sympy import symbols, Poly,expand,prod,div
u,v,w,g,k,r,a,b,c=symbols('u v w g k r a b c');Z0=(u,v,w,g,k,r,a,b,c)
def go(tt,d):
 q=w if d==2 else d*u
 m=[v+t*u for t in tt];s=sum(m);P=v;Q=q;es=P*P+P*Q+Q*Q
 num=Poly((u+s)*es+P*Q*(P+Q)+u*s*s+prod(m),u,v,w,modulus=2)
 j0,l=div(num,Poly(u*u,u,v,w,modulus=2));assert l.is_zero
 F_=u+s+2*(a+b+c)+2*(g+j0.as_expr()+2*k)
 X=[u/4,u/4+v/2,u/4+q/2+r,u/4-v/2-q/2+F_-r]+[(v+t*u)/2+h for t,h in zip(tt,(a,b,c))]
 X=[expand(z)for z in X];co=[[F(z.coeff(h))for h in Z0]for z in X]
 # Direct ordinary coefficients of 4(e3 - g*e2), no symbolic fractions after summing.
 def accum(M,key,val):M[key]=M.get(key,F(0))+val
 M={}
 for i,j,h in it.combinations(range(7),3):
  for x,cx in enumerate(co[i]):
   if cx:
    for y,cy in enumerate(co[j]):
     if cy:
      for z,cz in enumerate(co[h]):
       if cz:accum(M,tuple(sorted([x,y,z])),4*cx*cy*cz)
 for i,j in it.combinations(range(7),2):
  for x,cx in enumerate(co[i]):
   if cx:
    for y,cy in enumerate(co[j]):
     if cy:accum(M,tuple(sorted([3,x,y])),-4*cx*cy)
 assert all(z.denominator==1 for z in M.values())
 # Full ordered off-diagonal matrix (NOT merely its diagonal correction):
 Gamma={}
 for h,o in it.product(range(9),repeat=2):
  coeff=4*sum(co[i][h]*co[j][o]for i in range(7)for j in range(7)if i!=j)
  assert coeff.denominator==1
  accum(M,tuple(sorted([h,o,o])),coeff)
 red={key for key,val in M.items() if val%2 and (0 not in key and 2 not in key)}
 assert red=={(1,1,1)},(d,tt,red)
 # Independent specialization to one physical coordinate: put u=w=g=k=r=a=b=c=0, v=1.
 # The h2,h3 contributions are set zero; they are even in the full verification after multiplication by 4.
 zz=[l[1]for l in co];E1=sum(zz);E2=sum(x*y for x,y in it.combinations(zz,2));E3=sum(x*y*z for x,y,z in it.combinations(zz,3))
 val=4*(-2*E1+2*E2-E3);assert val.denominator==1 and val%2==1
 print('PASS',d,tt,'J0',str(j0.as_expr()),'residual v^3, unary=',val)
for d in (0,1):
 for tt in ([0,0,1],[0,1,1]):go(tt,d)
go([0,0,1],2)
