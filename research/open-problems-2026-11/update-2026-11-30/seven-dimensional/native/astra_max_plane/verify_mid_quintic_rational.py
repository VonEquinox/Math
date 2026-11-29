"""Exact Q lift of residue-balanced (5,7) witness. The 30 red points are
defined by the actual curves, not claimed individually rational."""
from fractions import Fraction as F
import sympy as S,math
x,y,t=S.symbols('x y t')
I=list(range(1,6));s=S.Poly(math.prod(t-j for j in I),t)
C0=sum(c*x**(k%2)*y**(k//2) for (k,),c in (s**2).terms())
A=226*x**3+158*x*x*y+342*x*x+333*x*y*y+195*x*y+328*x-147*y**3+491*y*y-3*y-370
C=C0+(y-x*x)*A;u=[156,650,38,730,925]
ls=[(1,b,-i-b*i*i) for i,b in zip(I,u)]+[(1,591,228)]
def h(z,r):return z[0]*r+z[1]*r*r+z[2]
wt=[]
for i in I:
 U,V,W=ls[i-1];j=int(S.diff(C,y).subs({x:i,y:i*i}))
 w=(U+2*i*V)*math.prod(h(L,i) for n,L in enumerate(ls) if n!=i-1)
 wt.append(F(w,j*int(s.diff().eval(i))**2))
a,b,c=[sum(z*(i if j==0 else i*i if j==1 else 1) for z,i in zip(wt,I)) for j in range(3)]
d=-(a+940*b)/c;ls.append((1,940,d))
assert sum(z*h(ls[-1],i) for z,i in zip(wt,I))==0
p=1009
def mod(z):z=F(z);return z.numerator*pow(z.denominator,-1,p)%p
assert [[mod(z) for z in L] for L in ls]==[[1,156,852],[1,650,425],[1,38,664],[1,730,424],[1,925,77],[1,591,228],[1,940,258]]
assert all(h(ls[i-1],i)==0 and all(h(L,i) for n,L in enumerate(ls) if n!=i-1) for i in I)
print('C0 from s=sum ci t^i via C0=sum coeff(s^2)_j x^(j%2)y^(j//2)')
print('G factors over Q:',ls)
print('seventh constant numerator, denominator',d.numerator,d.denominator)
print('exact balanced residue: 0 over Q; good reduction 1009 matches every integer coefficient')
