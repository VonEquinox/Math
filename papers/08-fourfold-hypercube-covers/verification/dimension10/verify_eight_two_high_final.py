from fractions import Fraction as F
from random import Random
from itertools import combinations, permutations
from functools import reduce
from operator import mul
R=Random(758941)
def ev(a,x,t=1):return sum(u*v**t for u,v in zip(a,x))
def prod3(a,b):return [sum(a[j]*b[i-j]for j in range(i+1))for i in range(4)]
def add(a,b,i=1,j=1):return [i*u+j*v for u,v in zip(a,b)]
def generate(odd=False):return [F(2*R.randrange(-4,5)+1 if not j and odd else R.randrange(-5,6))for j in range(4)]
def factor(a,z):return [1,-ev(a,z),-ev(a,z,2),-2*ev(a,z,3)]
def mod(x,m):return x.numerator*pow(x.denominator,-1,m)%m
def esym(a,k):return sum(reduce(mul,w)for w in combinations(a,k))
for it in range(360):
 U,M,N,D=generate(True),generate(),generate(),generate(); E=[generate()for _ in range(4)];A,B,C=U,M,N
 for j in (2,3):E[j]=add(add(D,generate(),1,2),U,1,R.randrange(2))
 ws=[add(U,E[0],1,2),add(U,E[1],1,2),M,add(add(U,M,1,-1),E[2],1,2),N,add(add(U,N,1,-1),E[3],1,2)]
 g=[-2*v-sum(a[j]for a in ws)/2+4*R.randrange(-4,5)for j,v in enumerate(U)] # h1 = -g and J1=2U mod4
 for case in (0,1):
  z=generate()
  if case:z[0]=-sum(u*x for u,x in zip(U[1:],z[1:]))/U[0]
  u,b,c,d=[ev(a,z)for a in [U,M,N,D]];w=[ev(a,z)for a in ws]
  J=factor(g,z)
  for v in ws:J=prod3(J,factor([t/2 for t in v],z))
  K,L=4*J[2],8*J[3];rr=(L-u*K)/2
  assert mod(K-esym(w,2),4)==0
  assert mod(L+esym(w,3)-2*(-ev(g,z)*esym(w,2)+sum(w[i]*ev(ws[j],z,2)for i in range(6)for j in range(6)if i!=j)),4)==0
  p=(b+c)*(u+b+c)
  assert mod(rr-(u**3+u*p+ev(E[2],z)*b*(b+u)+ev(E[3],z)*c*(c+u)),2)==0
  full=prod3(prod3(J,factor([t/4 for t in U],z)),factor([v/4+t for v,t in zip(U,D)],z))[3]
  assert mod(16*full-(2*L-2*u*K-4*d*K+u*u*J[1]+2*u*ev(U,z,2)+4*(u*ev(D,z,2)+d*ev(U,z,2))),8)==0
# six-low class with P depending essentially on <=2 forms includes no anisotropic binary P.
exec((__import__('pathlib').Path(__file__).parent/'verify_two_high_low_masks.py').read_text())
for r in range(1,4):
 v=[lin(r,i)for i in range(1,1<<r)];anis={x^y^(x&y)for x,y in combinations(v,2)}
 for a in combinations_with_replacement(range(1,1<<r),6):
  if reduce(xor,a)==0 and rank(a)==r:assert vals(a,r)not in anis
print('PASS 720 two-high full convolved rational jets, integer e2/e3, physical transverse remainders and all 6-place anisotropic classifications.')
