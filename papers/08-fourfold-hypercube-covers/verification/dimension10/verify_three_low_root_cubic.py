from sympy import symbols,Poly,expand,diff
from itertools import combinations
u,v,g,k,r,a,b,c=symbols('u v g k r a b c');V=(u,v,g,k,r,a,b,c)
S=2*u+2*v+2*(a+b+c);J=g+v+2*k;F=u+S+2*J
X=[u/4,u/4+r,u/4+v/2,u/4-v/2+F-r,u/2+a,v/2+b,(u+v)/2+c]
base=Poly(4*(sum(i*j*k for i,j,k in combinations(X,3))-g*sum(i*j for i,j in combinations(X,2))),*V)
assert all(t.q==1 for m,t in base.terms())
T=0
for x in V:
 for y in V:
  z=expand(4*sum(diff(h,x)*diff(h,y)for h in X));assert z.q==1
  if int(z)%2:T+=x*y**2
assert T==u**3+u**2*v+u*v**2
assert Poly(base.as_expr()+T-u*u*(b+k)-u*v*(a+b+c+g+r)-v*v*(b+c+r+v),*V,modulus=2).is_zero
print('PASS: exact reduced ordinary cubic and all coefficientwise-power corrections.')
