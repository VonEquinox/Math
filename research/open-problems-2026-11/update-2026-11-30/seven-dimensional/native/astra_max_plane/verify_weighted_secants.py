"""Independent plane/sheet/weighted-jet replay using the original five real signs.
No data files, rank search, numerical orientations, or root-selection assumptions.
"""
import sympy as sp
from itertools import product
x,y,z,t,c,v,h=sp.symbols('x y z t c v h')
O=sp.ones(4)-2*sp.eye(4)
same=sp.Matrix([x,y,y,z]);p,q,qq,u=O*same
assert q==qq
def coord(e):
 return [sp.expand(a) for a in e]
sg=lambda a,b: a==b or a==-b
E=[sp.Matrix([1,1,-1,-1]),sp.Matrix([1,-1,1,-1]),sp.Matrix([1,-1,-1,1])]
actual=set()
for vv in product([1,-1], repeat=4):
 if vv[0]==1 and vv.count(-1)==2:
  new=O*sp.Matrix(vv);actual.add(tuple(new/new[0]))
assert {tuple(a)for a in E}==actual
M=sp.Matrix([-1,0,0,1]);assert sp.Matrix.hstack(M,*E[:2]).rank()==2
uu=-t+c*t**2
original=O.inv()*sp.Matrix([t,1,1,uu])
assert original[1]==original[2] and sp.factor(original[1])==c*t**2/4
inv=sp.diag(1/t,1,1,1/uu)*sp.ones(4,1)*uu
assert all(sp.limit(vv,t,0)==w for vv,w in zip(inv,M))
# Direct exponent comparison on homogeneous monomials for nonuniform examples,
# including a case where the extracted u power is negative.
for d,a,b in [(5,3,2),(8,2,3),(11,6,7),(9,4,5),(10,3,3)]:
 for i,j,k in product(range(d+1),repeat=3):
  l=d-i-j-k
  if not (0<=l<=d-a and 0<=i<=d-b and max(j,k)<=d-a):continue
  # Ssharp((u/t),u,u,1) / ((u/t)^(d-b) u^(d-2a)):
  a_t=-(d-b-i)+(d-b);a_u=d-b-i+d-a-j+d-a-k-(d-b)-(d-2*a)
  assert a_t==i and a_u==l
A,B,C=x+y,x+z,y+z
for P in ((-1,1,1),(1,-1,1),(1,1,-1)):
 assert sum(bool(f.subs(dict(zip((x,y,z),P)))) for f in (A,B,C))==1
S,T,U=sp.symbols('S T U')
forms=[S+T-4*U,3*S-2*T-2*U,S+U-4*T]
Am,Bm={S:1,T:1,U:sp.Rational(1,2)},{S:1,T:sp.Rational(1,2),U:1}
for eq,pt,L in [((S+T)*U-S*T,Am,forms[0]),((S+U)*T-S*U,Bm,forms[2])]:
 assert eq.subs(pt)==0
 tangent=sum(eq.diff(i).subs(pt)*i for i in [S,T,U]);assert sp.expand(-2*tangent-L)==0
assert forms[1].subs(Am)==forms[1].subs(Bm)==0 and sp.Matrix([[l.coeff(i)for i in (S,T,U)]for l in forms]).det()!=0
pull={S:1/A,T:1/B,U:1/C}
LA,L0,LB=[l.subs(pull)for l in forms];H=LA*LB/L0**2;G=x*y*A**5*B**7*C**7*L0**4
N=lambda F:sp.diff(F,x)-2*sp.diff(F,z)
# Verify the derivative comes from the full five-variable symmetric polynomial,
# by differentiating elementary symmetric generators separately.
from itertools import combinations
e=sp.symbols('e0:5')
for j in range(1,6):
 ee=sum(sp.prod(a)for a in combinations(e,j));PP=ee.subs(dict(zip(e,[x,x,y,y,z])))
 assert sp.expand(N(PP).subs(z,x))==0
at=lambda F:sp.factor(F.subs({x:1,z:1,y:v}))
assert sp.factor(at(H)-5/v+1)==0 and sp.factor(at(G)-128*v**5*(v+1)**8)==0
at_h=lambda F:sp.factor(at(F).subs(v,5/(h+1)))
ng,nh=at_h(N(G)/G),at_h(N(H)); assert ng.subs(h,0)==-sp.Rational(2,3)
assert nh.subs(h,0)==0 and sp.limit(nh/h,h,0)==-sp.Rational(1,12)
identity=sp.apart(-ng/nh,h)
assert sp.residue(identity,h,0)==-8
print('inverse secant point, both weighted tangents, macro axes and conductor passed')
print('N log(g) =',ng,'; N h =',nh,'; required log derivative / r =',identity)
for m in range(25):
 for r in range(1,9):
  alive=[(i,m-i-l,l)for i in range(m+1)for l in range(m+1-i)if m+i-l>=4*r and m+l-i>=4*r]
  assert bool(alive)==(m>=4*r) and (m!=4*r or all(i==l for i,j,l in alive))
print('all 200 dual weighted monomial cones verified; finite uniform equality impossible')

extra=at_h(N(B*C*L0)/(B*C*L0));assert sp.factor(extra-3*h*(h+1)/(2*(h+6)))==0
print("additional mixed parity coefficient:",extra,"; at critical place:",extra.subs(h,0))
