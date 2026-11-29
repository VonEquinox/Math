"""Original-plane exact jets over Z[w], w^2+w+1=0; verifies all positive
algebraic blocks and the integer-envelope identity independently by dynamic programming."""
import sympy as s
from itertools import product,combinations
from math import comb
from fractions import Fraction as F
from math import ceil
x,y,z,w,t=s.symbols('x y z w t')
e1=x+y+z;e2=x*y+x*z+y*z;e3=x*y*z
Q=-e1**5+6*e1**3*e2-9*e1**2*e3-6*e1*e2**2+9*e2*e3
D1=e1**4-5*e1**2*e2+3*e2**2+6*e1*e3;D2=e1**4-3*e1**2*e2+3*e2**2
V=s.expand((3*D1**2+D2**2)/4)
R=(x-w*y)*(y-w*z)*(z-w*x)
H=s.prod(i**2+i*j+j**2 for i,j in combinations((x,y,z),2));L=e1
def con(eta):return (1+2*eta)*(x*x+y*y+z*z)+(eta-1)*e2
K=con(w)*con(w*w)
def c(eta,l):u,v,j=l;return (1+eta)*(u*u+v*v)+eta*u*v+(u+v)*j-j*j
W=[(1,0),(0,1),(-1,-1)]
def jets(expr,m=7):
 pp=s.Poly(expr.subs(z,1),x,y,w)
 ans={}
 for a,b in product(range(3),repeat=2):
  # chart z=1; compare local Hasse coefficients exactly in Z[w]
  for deg in range(m+1):
   nz=[]
   for i in range(deg+1):
    j=deg-i; h=[0,0]
    for (u,v,r),co in pp.terms():
     if u<i or v<j:continue
     value=co*comb(u,i)*comb(v,j);Z=W[((u-i)*a+(v-j)*b+r)%3]
     h[0]+=value*Z[0];h[1]+=value*Z[1]
    if any(h):nz.append(tuple(h))
   if nz:ans[a,b]=(deg,nz[0]);break
  assert (a,b) in ans
 return ans
def check(label,f,d,aa,bb):
 J=jets(f);A=sorted(v[0] for (i,j),v in J.items() if (i,j)!=(0,0) and len({i,j,0})==2);B=sorted(v[0] for (i,j),v in J.items()if len({i,j,0})==3)
 assert J[0,0][0]==0 and A[0]>=aa and B[0]>=bb and s.Poly(f,x,y,z).total_degree()==d
 print(label,'white',J[0,0][1],'A orders',A,'B orders',B)
 return J
g=s.Poly((-Q).subs({x:t,y:1,z:2}),t,modulus=5);T=s.Poly(t,t,modulus=5)
assert s.gcd(T**5-T,g).degree()==0
h=T
for i in range(5):h=(h**5)%g
assert h==T
assert s.factor(Q.subs({x:1,y:1}))==(4-z)*(z*z+z+1)**2 or s.expand(Q.subs({x:1,y:1})-(4-z)*(z*z+z+1)**2)==0
VV=s.Poly(V.subs({x:1+t,y:1-t}),t);assert s.expand(VV.nth(0)-(z*z-5*z+13)*(z*z+z+1)**3)==0
assert s.expand(VV.nth(2)-54*z*(z-1)*(z*z+z+1))==0
for label,expr,d,a,b in [('Q',Q,5,2,1),('H',H,6,2,3),('V',V,8,3,2),('K',K,4,1,2),('R',R,3,1,0),('L',L,1,0,1)]:check(label,expr,d,a,b)
C=[check('conic',c(eta,abc),2,0,0) for eta in [w,w*w] for abc in [(x,y,z),(y,z,x),(z,x,y)]]
for i,j in product(range(3),repeat=2):assert sum(cc[i,j][0] for cc in C)==(5 if len({i,j,0})==2 else 0)
gens=[(2,1,5),(2,3,6),(3,2,8),(1,2,4),(1,0,3),(0,1,1),(5,0,12),(1,1,4)]
cost={(0,0):0}
for n in range(1,101):
 for a in range(max(0,n-50),min(50,n)+1):
  b=n-a
  v=min(d+cost[(max(0,a-u),max(0,b-v))]for u,v,d in gens if min(a,u)+min(b,v)>0)
  ex=ceil(max(F(12*a+b,5),F(9*a+2*b,4),F(3*a+2*b,2)))+int(a%2 and b==3*(a//2)+1)
  assert v==ex,(a,b,v,ex)
  cost[a,b]=v
print('Frobenius irreducibility, diagonal octic jets and full integer-envelope DP 0..50:',len(cost),'PASS')
