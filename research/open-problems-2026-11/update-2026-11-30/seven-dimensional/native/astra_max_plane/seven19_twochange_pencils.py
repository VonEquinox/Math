"""For the three Hermite-nullity-2 pairs, a factored real quadratic must have homogenized symmetric rank at most two. All possible members of three pencils verified with symbolic exact arithmetic."""
from seven19_rowrigidity import *
import sympy as sp
from functools import reduce
def go(u,v):
 E=[e for k in range(3)for e in mon(6,k)];m=7-coverage+I[:,[u,v]].sum(axis=1);rows=[]
 for x,r in zip(X,m):
  for k in range(max(0,r)):
   for b in mon(6,k):rows.append([int(np.prod([comb(a,j)if a>=j and (a==j or h)else 0 for a,j,h in zip(e,b,x)]))for e in E])
 A,B=sp.Matrix(rows).nullspace();xs=sp.symbols('x0:6');H=[-1+sum(a*x for a,x in zip(l['a'],xs))for l in M];base=sp.Poly(H[u]*H[v],*xs);LA=sp.Matrix([base.coeff_monomial(e)for e in E]);D=A if A.rank()==1 and LA.row_join(A).rank()==2 else B
 def matrix(y):
  Z=sp.zeros(7,7)
  for h,e in zip(y,E):
   ix=[j for j,a in enumerate(e)for _ in range(a)]+[6]*(2-sum(e));i,j=ix
   if i==j:Z[i,j]+=2*h
   else:Z[i,j]+=h;Z[j,i]+=h
  return Z
 A=matrix(LA);B=matrix(D);U=sp.symbols('t');F=A+U*B;g=None;ex=[]
 for rows in combinations(range(7),3):
  for cols in combinations(range(7),3):
   h=sp.Poly(F.extract(rows,cols).det(),U,domain=sp.QQ)
   if h.is_zero:continue
   if g is None or sp.gcd(h,g).degree()<g.degree():ex.append((rows,cols,str(h.as_expr())))
   g=h if g is None else sp.gcd(g,h)
   if g.monic()==sp.Poly(U,U,domain=sp.QQ):break
  if g is not None and g.monic()==sp.Poly(U,U,domain=sp.QQ):break
 assert g is not None and sp.Poly(g,U).eval(0)==0
 roots=sp.Poly(g,U).all_roots();assert all(z==0 or (LA+z*D)[0]==0 for z in roots)
 if B.rank()<=2:assert D[0]==0
 print(u,v,'gcd',sp.factor(g.as_expr()),'rank_infty',B.rank(),'witness',ex,flush=True)
 for h in sp.solve(g.as_expr(),U):
  if h!=0:print('other',h,sp.factor(sum(c*reduce(lambda a,b:a*b,[x**k for x,k in zip(xs,e)],1)for c,e in zip(LA+h*D,E))),flush=True)
 if B.rank()<=2:print('infty',sp.factor(sum(c*reduce(lambda a,b:a*b,[x**k for x,k in zip(xs,e)],1)for c,e in zip(D,E))),flush=True)
if __name__=='__main__':
 for i,j in ((1,4),(1,5),(1,6)):go(i,j)
