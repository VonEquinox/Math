"""Read and finish the exact projective quadratic-field determinant list:
the only rational-quadratic roots of all necessary minors (or infinity)
must still preserve each true raw endpoint row sign and six strict scales."""
from t10_last8_exact_pencil import *
from itertools import combinations
from fractions import Fraction
def pair(x):
 x=sp.expand(x);c=x.coeff(sp.sqrt(5));a=sp.expand(x-c*sp.sqrt(5))
 assert c.is_Rational and a.is_Rational
 return (Fraction(a-c),Fraction(2*c))
def scales(q,X):
 V=[[dot(u,X)for u in shape(h)[0]]for h in q]
 V=[[v if sign(next(z for z in r if z!=O))>0 else neg(v)for v in r]for r in V]
 B=[]
 for s in (U1,U2):B.extend([[mul((k,0),v)for k,v in zip(s,r)]for r in zip(*V)])
 cov=0
 for k in range(1,7):
  for I in combinations(range(6),k):
   X=ker([[r[j]for j in I]for r in B])
   if len(X)!=1:continue
   s=[sign(v)for v in X[0]]
   if min(s)>0 or max(s)<0:cov|=sum(1<<j for j in I)
 return cov==63
L=json.loads((P/'t10_last8_pencil_ledger.json').read_text())
assert len(L)==6
end=[]
for g,b,q,aux in L:
 Z=Z0[g][1];B=Z[b];K=findK(q,B)
 if aux[0]=='exact pencil':
  assert aux[1][0]==6
  p=sp.Poly(sp.sympify(aux[2],locals={'t':t}),t,extension=sp.sqrt(5))
  fact=p.factor_list()[1];assert sum(z*q.degree()for q,z in fact)==p.degree() and all(q.degree()==1 for q,z in fact)
  r=[sp.simplify(-q.nth(0)/q.nth(1))for q,z in fact]
  R=[(z,tuple(add(a,mul(pair(z),b))for a,b in zip(*K)))for z in r]
 else:
  assert len(K)==1
  R=[('point',K[0])]
 for z,x in R:
  D=[]
  for h in (*q,B):
   U=[dot(r,x)for r in shape(h)[0]]
   if not any(U):D.append('zero complete shape');continue
   ev={sign(a)for i,a in enumerate(U)if not h>>i&1}
   D.append(None if ev in [{1},{-1}] else 'positive row disappears or sign changes')
  yes=not any(D)and scales(q,x)
  print('atlas',g,'test projective root',z,'exact support violations',D,'six positive scales?',yes,flush=True)
  if yes:end.append((g,b,q,str(z),x))
print('true final continuous grid candidates',len(end),flush=True)
(P/'t10_last8_fixed_slopes.json').write_text(json.dumps([(g,b,q,z,[[str(a),str(b)]for a,b in x])for g,b,q,z,x in end],separators=(',',':'))+'\n')
