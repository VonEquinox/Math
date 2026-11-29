import sympy as S
x,y,z,p,q,u=S.symbols('x y z p q u')
U=p*(q+u);V=u*(p+q);W=q*(p+q)*(q+u)*(p+u)
cone={q:1,u:-p/(1+2*p)}
assert S.cancel((U+V).subs(cone))==0
assert S.cancel((W-2*V**2).subs(cone))==0
coords={x:(2*q+u-p)/4,y:(p+u)/4,z:(2*q-u+p)/4}
Q1=(x-z)**2-2*y*(x+z)-4*y*y
Q2=(y-z)**2-2*x*(y+z)-4*x*x
assert S.cancel(Q1.subs(coords).subs(cone))==0
R=Q2**2*x**3*(x+z)**7*(y+z)**3*(x+y)**3
out=S.factor((R.subs(coords)/(q**4*V**8)).subs(cone))
assert S.cancel(out+S.Rational(25,8192)*(p-1)**2*(p*p-p-1)**3/p**8)==0
print('conic generators and both merge polynomials verified; forbidden nonconstant quotient:',out)
