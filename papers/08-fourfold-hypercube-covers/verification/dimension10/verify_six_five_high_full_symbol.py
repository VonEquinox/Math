"""Universal coefficient identity (not random substitutions): uses linearity of each
physical power, and Y^[2]−Y² ∈2Z_(2)[z]; Y^[3] is otherwise an independent formal symbol."""
import sympy as s
from itertools import combinations
names='U V P M A B h'; vs=s.symbols(names);U,V,P,M,A,B,h=vs
ids=lambda t:s.symbols(' '.join(k+t for k in names.split()))
w2,w3=ids('q'),ids('c')
h2,h3=s.symbols('h2 h3')
def sub(F,S):return F.xreplace(dict(zip(vs,S)))
def qp(F):return sub(F,[v*v+2*z for v,z in zip(vs,w2)])
def cp(F):return sub(F,w3)
T=U+2*P;J=T/4;X=U/8;Z=V/8;L=M/2;E1=-T+2*V+4*A;E2=2*(U+V)+4*B
F1=h-E2-J;F2=h-E1-J;rows=[X,F1-X,Z,F2-Z,L,J-L]
j=(h3-h2*sum(rows)+h*(-sum(map(qp,rows))+sum(i*j for i,j in combinations(rows,2)))-2*sum(map(cp,rows))+sum(qp(i)*j for r,i in enumerate(rows)for k,j in enumerate(rows)if k!=r)-sum(i*j*k for i,j,k in combinations(rows,3)))
D=U+V;K=(D**2-qp(D))/2;R=D*K+U**2*(A+h+M)+V**2*(B+P+V+U)+V*P**2
p=s.Poly(s.expand(16*j-R),*vs,*w2,*w3,h2,h3)
assert all(c.q==1 and int(c)%2==0 for c in p.coeffs())
print(f'PASS: full (3^4,2,1) small jet in {len(p.gens)} free formal variables, {len(p.coeffs())} universal residual coefficients all even.')
