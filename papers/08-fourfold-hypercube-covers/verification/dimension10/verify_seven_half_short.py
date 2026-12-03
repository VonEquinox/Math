"""Intrinsic integer lifts, four small polynomial-space certificates. Sums of selected cubic coefficients are GF(2) linear functionals."""
from itertools import combinations,product
import sympy as S
x,y,z=S.symbols('x y z');v=(x,y,z);Flist=[(1,1,1,2,2,3,3),(1,1,1,2,3,4,5),(1,1,2,2,3,3,4),(1,2,3,4,5,6,7)]
for F in Flist:
 k=max(F).bit_length();V=v[:k]
 A=[sum(V[j]for j in range(k)if u>>j&1)for u in F]
 def es(V,m):return sum(S.prod(q)for q in combinations(V,m))
 E3=S.Poly(es(A,3),*V);assert all(q%2==0 for q in E3.coeffs())
 T=S.expand(E3.as_expr()/2+sum(h*j**2 for i,h in enumerate(A)for m,j in enumerate(A)if i!=m))
 QS=[es(A,2)]+[es(A[:i]+A[i+1:],2)for i in range(7)]
 mons=[t for t in product(range(4),repeat=k)if sum(t)==3]
 def bits(p):
  q=S.Poly(p,*V);return sum((int(q.coeff_monomial(m))%2)<<i for i,m in enumerate(mons))
 tar=bits(T);cols=[bits(q*t)for q in QS for t in V];w=min((m for m in range(1,1<<len(mons))if (m&tar).bit_count()%2 and all((m&b).bit_count()%2==0 for b in cols)),key=int.bit_count)
 mon=lambda p:' '.join(''.join(str(a)+('^'+str(e)if e>1 else '') for a,e in zip(V,m)if e)for i,m in enumerate(mons)if p>>i&1)
 print(F,': RHS',mon(tar),'; charged coeff',mon(w),'; nonzero quadratic generators',sorted(set(str(S.Poly(q,*V,modulus=2).as_expr())for q in QS)))
