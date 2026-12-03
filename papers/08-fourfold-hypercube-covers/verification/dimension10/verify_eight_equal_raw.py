from itertools import combinations
import sympy as s
a,b,c,t=s.symbols('a b c t');V=[t+(a if j&1 else 0)+(b if j&2 else 0)+(c if j&4 else 0)for j in range(8)]
m=lambda p:s.Poly(p,a,b,c,t,modulus=2).as_expr()
es=lambda q,k:sum(s.prod(w)for w in combinations(q,k))
assert m(es(V,2))==0 and m(sum(V))==0 and m(sum(x**3 for x in V))==0
assert m(es(V,3)/2)==a**2*b+a*b**2+a**2*c+a*c**2+b**2*c+b*c**2+a*b*c
assert all(m(es(V[:i]+V[i+1:],2))==m(u**2)for i,u in enumerate(V))
print('PASS affine-eight cubic squarefree coefficient 1 vs square-generated terms')
