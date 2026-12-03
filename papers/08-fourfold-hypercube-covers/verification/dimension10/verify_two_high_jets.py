"""Generate mixed true-jet identities from integral symmetric products; unrelated to solving the full cover."""
from fractions import Fraction as F
from random import Random
from itertools import combinations
from functools import reduce
from operator import xor
R=Random(924789)
def ev(u,z,t=1):return sum(x*y**t for x,y in zip(u,z))
def val(z):return z.numerator*pow(z.denominator,-1,2)%2
def vmod(z,m):return z.numerator*pow(z.denominator,-1,m)%m
def pprod(a,b,n=3):return [sum(a[i]*b[j-i]for i in range(j+1)if i<len(a) and j-i<len(b))for j in range(n+1)]
def cubic(W,z,good):
 a=[F(1),F(R.randrange(-3,4)),F(R.randrange(-3,4)),F(R.randrange(-3,4))]
 J=a[:]
 for r in good:J=pprod(J,[1,-ev(r,z),-ev(r,z,2),-2*ev(r,z,3)])
 for r in W:J=pprod(J,[1,-ev(r,z)/2,-ev(r,z,2)/2,-ev(r,z,3)])
 return J
def lift(m):return [F(2*R.randrange(-5,6)+x)for x in m]
def true(U,z):return [(-sum(a*b for a,b in zip(U[1:],z[1:]))/U[0])]+z[1:]
for i in range(420):
 # physical m=5 type A,A,A,B,C; high H=B. Ensure odd pivot at coordinate 0.
 B=[1]+[R.randrange(2)for j in range(3)];A=[R.randrange(2)for j in range(4)];C=[a^b for a,b in zip(A,B)]
 U=lift(B);c=F(R.choice([1,3,5,-1]));D=lift([R.randrange(2)for _ in A]);V=[c*u+4*d for u,d in zip(U,D)]
 W=[lift(x)for x in [A,A,A,B,C]]
 z=[F(R.randrange(-5,6))for _ in A]; good=[lift([R.randrange(2)for _ in A])]
 def check(z):
  J=cubic(W,z,good);u,v=ev(U,z),ev(V,z);u2,v2=ev(U,z,2),ev(V,z,2);u3,v3=ev(U,z,3),ev(V,z,3)
  for a in (2,3,4,6):
   f=pprod(pprod(J,[1,-u/2**a,-u2/2**a,-2*u3/2**a]),[1,-v/4,-v2/4,-v3/2])[3]*2**(a+2)
   assert f==2**(a+2)*J[3]-(4*u+2**a*v)*J[2]-(4*u2+2**a*v2)*J[1]-8*u3-2**(a+1)*v3+u*v*J[1]+u*v2+v*u2
   if a==3:
    assert vmod(f+(1+2*c)*u*(4*J[2])-c*u*u*J[1]-2*c*u*u2,4)==0
  return J
 check(z);t=true(U,z);J=check(t);T=val(2*J[2]);Z=val(4*J[3]);odd=[val(ev(r,t))for r in W]
 assert sum(odd)in(0,4)
 if T==0:assert Z==int(any(odd))
# On 6 labels exact antichain of E2=0 and the different-mask product P=xy.
exec((__import__('pathlib').Path(__file__).parent/'verify_two_high_low_masks.py').read_text())
patterns=[(1,)*6,(1,1,1,1,2,2),(1,1,2,2,3,3),(1,1,2,2,4,4),(1,1,2,3,4,5)]
for p in patterns:
 r=rank(p);P=vals(p,r);L=[lin(r,i)for i in range(1<<r)]
 ff=[(i,j)for i in range(1,1<<r)for j in range(i+1,1<<r)if L[i]&L[j]==P]
 if p==patterns[-1]:assert ff==[(6,7)]
 else:assert ff==[]
 assert (P==0)==(p==patterns[2])
print('PASS 3360 full two-high dyadic cubic scalar checks, 840 transverse modulo-4 identities, 420 true-pivot carry evaluations and all 6-bit factorizations.')
