"""Small independent coefficient and parameter checks for the capped cube classification."""
from collections import Counter
from itertools import product,combinations
from fractions import Fraction as Q
from pathlib import Path
import json
import sympy as sp
from capped_seven_certificate import check
X=sp.symbols('x:3');x,y,z=X;s=sum(X);E2=x*y+x*z+y*z;E3=x*y*z
sets={T:1-sum(X[i] for i in T) for l in (1,2,3) for T in combinations(range(3),l)}
C=(s-1)**2-(s-1)*E2+2*E3
F7=sp.prod(sets[i,]**2 for i in range(3))*sp.prod(sets[T]for T in sets if len(T)==2)*(1-s)*C
cert=check(json.loads((Path(__file__).parent/'certificate_examples'/'toric_capped_three_k7.json').read_text())['terms_bernstein_orbits'])
assert sp.Poly(F7,*X).as_dict()==cert
H=sp.prod(v for T,v in sets.items() if len(T)<=2);u=(s-1)/2;Z=tuple(t-u for t in X)+(u,);a,b,c,d=Z;J=H*(d*(a*b+a*c+b*c)-a*b*c)

def facts(P,expected_degree, Daxis, native_orders):
 P=sp.Poly(P,*X);assert P.total_degree()==expected_degree and [P.degree(i) for i in range(3)]==Daxis
 for v in product(range(2),repeat=3):
  G=P.as_expr().subs(dict(zip(X,[X[i]+a for i,a in enumerate(v)])),simultaneous=True);order=min(sum(a)for a in sp.Poly(G,*X).as_dict());assert order==native_orders[sum(v)],(v,order)
facts(J,9,[6]*3,[0,5,5,5]);facts(C,3,[2]*3,[0,2,1,1]);print('native J degree, each-axis degrees, seven multiplicities; F7 comparison including all 368 ordinary coefficients: PASS')

def ceil(x):return -((-x.numerator)//x.denominator)
base={2:(1,0,1),3:(1,1,0),4:(2,0,2),5:(2,1,1),6:(2,1,2)}
for k,(a,b,c) in base.items(): assert a+2*b+c==k and min(2*a+2*b,3*a)>=k and 3*a+3*b+c==ceil(Q(11*k,6))
for k in range(2,201):
 for d in range(k,2*k+3):
  j=min(k//5,d-k);l=k-5*j
  if l==1:constructed=9*(j-1)+11;ax=6*(j-1)+6
  else:constructed=9*j+ceil(Q(11*l,6));ax=6*j+l
  target=ceil(max(Q(9*k,5),2*k-Q(d,6)));assert constructed==target and ax<=d
 # Direct bounded integer optimization for the all-tight linear normal case.
 m=3*k-max(min(3*(k//2-c),(2*k-3*c)//2)+2*c for c in range(k//2+1));assert m==ceil(Q(11*k,6))+(k%6==1)
 if k%6==1:
  h=k//6;norms=Counter({(1,0,0):2*h,(0,1,0):2*h,(0,0,1):2*h,(1,1,0):h,(1,0,1):h+1,(0,1,1):h+1,(1,1,1):2*h-1,(1,1,-1):1});assert sum(norms.values())==ceil(Q(11*k,6))
  assert [sum(c for v,c in norms.items() if v[i]!=0)for i in range(3)]==[k,k,k+1]
  for z in product(range(2),repeat=3):
   if any(z):assert sum(c for v,c in norms.items() if sum(a*b for a,b in zip(v,z))==1)==k+(z==(1,1,0))
print('periodic products, all integer budget cells up to k=200, exact all-tight linear integer allocation and one-extra-axis covers: PASS')
