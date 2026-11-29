"""A second exact verification using direct polynomial determinants in
QQ(sqrt5)[t] rather than interpolation. Only four necessary minors per
variable layout are used. Their gcd already gives all candidate roots."""
from t10_last8_exact_pencil import *
from itertools import permutations
from math import prod
from sympy.polys.domains import QQ
Q=QQ.algebraic_field(sp.sqrt(5));T=Q.poly_ring(t)
Y=T.gens[0];rr=sp.Poly((t-1)*(t-phi((1,1)))*(t+phi((0,1))),t,domain=Q)
sets=[[(0,1,4,32,33,34),(1,2,4,32,33,34),(6,7,8,32,33,34),(30,31,32,33,34,36)],[(0,1,2,4,32,33),(4,5,6,8,32,33),(29,30,31,32,33,36),(0,1,2,33,34,36)]]
perms=[(m,(-1)**sum(x>y for i,x in enumerate(m)for y in m[i+1:]))for m in permutations(range(6))]
def pd(M):
 a=T.zero
 for p,s in perms:
  L=[M[i][p[i]]for i in range(6)]
  if all(L):a+=s*prod(L,start=T.one)
 return sp.Poly(T.to_sympy(a),t,domain=Q)
seen=set()
for d,D0,n,z,typ in D:
 p,num,g,b,s,e,gg,*_=z
 v=Z0[g][1][b];K=findK(gg,v);assert len(K)==2
 a,c=[grid(gg,k)for k in K];assert len(ref(c)[0])==6
 G=[[T.from_sympy(phi(x))+T.from_sympy(phi(y))*Y for x,y in zip(r,s)]for r,s in zip(a,c)]
 match=[]
 for S0 in sets:
  p=sp.Poly(0,t,domain=Q)
  for I in S0:p=sp.gcd(p,pd([G[i]for i in I]))
  if p==rr:match.append(S0)
 assert match,(g,b,gg,p.as_expr())
 tag=(g,b,tuple(gg))
 assert tag not in seen;seen.add(tag)
 print('recomputed exact degree separators using four raw minors',g,'infinity rank six; gcd',str(sp.factor(rr.as_expr(),extension=sp.sqrt(5))),flush=True)
assert len(seen)==6
print('PASS exact all-six actual pencil constraints by polynomial determinant, independent of evaluation interpolation',flush=True)
