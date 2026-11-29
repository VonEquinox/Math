"""Exact coordinate and exponent checks for the protected 4-cube proof.

Run: python -B euler_cross_audit/verify_four_reciprocal_capacity.py
This checks the algebra used in FOUR_RECIPROCAL_CAPACITY_ZH.md, not
the complete geometric proof or attainment of the new lower bound.
"""

from sympy import Matrix, Poly, QQ, Rational, factor, gcd, symbols

x, y, z, p = symbols("x y z p")
Q1 = (x-z)**2 - 2*y*(x+z) - 4*y**2
Q2 = (y-z)**2 - 2*x*(y+z) - 4*x**2
assert gcd(Poly(Q1, x, y, z), Poly(Q2, x, y, z)).total_degree() == 0
# Over C a ternary quadratic is irreducible if its form has rank three.
M1 = Matrix([[1, -1, -1], [-1, -4, -1], [-1, -1, 1]])
assert M1.det() != 0

q = 1
u = -p / (1+2*p)
yy = (p+u)/4
xx = (q+(u-p)/2)/2
zz = q-xx
assert factor(Q1.subs({x: xx, y: yy, z: zz}, simultaneous=True)) == 0
assert factor(xx+(p**2-p-1)/(2*(1+2*p))) == 0
assert factor(Q2.subs({x: xx, y: yy, z: zz}, simultaneous=True)
              -5*(p-1)*(p+1)/(4*(1+2*p))) == 0

H = Matrix([[1, 1, 1, 1], [1, 1, -1, -1],
            [1, -1, 1, -1], [1, -1, -1, 1]])
L, w1, w2, v = (H * Matrix([1/p, 1, 1, 1/u])).applyfunc(factor)
assert L == 0 and w1 == w2 and v == -4
assert factor(w1-2*(p+1)/p) == 0
roots = Poly((p**2-p-1)*(p-1), p, domain=QQ)
assert gcd(roots, roots.diff()).degree() == 0
assert all(roots.eval(a) for a in [0, -1, Rational(-1, 2)])

# In the bivariate jet S_K(w,w,v), a monomial
# w1^i w2^j w3^h has i+j+h=g-K and i,j,h <= g-b.
# Eliminate h or (i+j) to get the two lower bounds on its exponents.
g, K, b, i, j, h = symbols("g K b i j h")
assert (g-K-h - (b-K)).expand() == g-b-h
assert (g-K-i-j - (2*b-g-K)).expand() == 2*g-2*b-i-j

A, B, D, r = symbols("A B D r")
a, b0, d = A-4*r, B-6*r, D-10*r
linear = (8*d-8*a-7*b0).expand()
assert linear == 8*D-8*A-7*B-6*r
assert linear.subs(r, (A+3*B)/2-D).expand() == 14*D-11*A-16*B
print("PASS: two distinct conics, three independent torus zeros, jet exponents, two-weight peeling")
