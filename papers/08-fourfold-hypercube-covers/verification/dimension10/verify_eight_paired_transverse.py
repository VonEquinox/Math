from fractions import Fraction as F
from random import Random
from itertools import product
R=Random(349829)
def add(x,y,t=1,s=1):return [t*a+s*b for a,b in zip(x,y)]
def rr():return [F(R.randrange(-4,5))for _ in range(4)]
def ev(x,z,k=1):return sum(a*b**k for a,b in zip(x,z))
def ff(x,z):return[1,-ev(x,z),-ev(x,z,2),-2*ev(x,z,3)]
def mul(a,b):return[sum(a[k]*b[j-k]for k in range(j+1))for j in range(4)]
def md(x,m):return int(x.numerator)*pow(int(x.denominator),-1,m)%m
for trial in range(600):
 U,D=rr(),rr();U[0]=2*U[0]+1; z=rr()
 if trial%2:z[0]=-sum(a*b for a,b in zip(U[1:],z[1:]))/U[0]
 eps=trial%2;W=[rr(),rr()];W.append([eps*h-a-b+2*r for h,a,b,r in zip(U,*W,rr())]);fs=[rr()for _ in range(3)]
 g=[-2*(1-eps)*u-sum(f[j]for f in fs)+4*r for j,(u,r)in enumerate(zip(U,rr()))]
 j=ff(g,z)
 for w,f in zip(W,fs):
  x=[v/2 for v in w];j=mul(mul(j,ff(x,z)),ff(add(f,x,1,-1),z))
 u,d=ev(U,z),ev(D,z);us=ev(U,z,2);K=4*j[2];Z=4*j[3];T=(K-eps*u*u)/2;L=(j[1]-2*(1-eps)*u)/4
 assert md(Z-sum(ev(w,z)**2*ev(f,z)for w,f in zip(W,fs)),2)==0
 hi=mul(mul(j,ff([k/4 for k in U],z)),ff([k/4+h for k,h in zip(U,D)],z))[3]
 reg=4*Z-2*u*K-4*d*K+u*u*j[1]+2*u*us+4*(u*ev(D,z,2)+d*us)
 assert md(16*hi-reg,8)==0
 calc=Z+u*(T+(us+u*u)/2+d*d)+u*u*(L+(eps+1)*d+eps*u)
 assert md(4*hi-calc,2)==0
print('PASS 600 full rational paired-low jets and transverse coefficient identities, both epsilon and true-pivot cases.')
