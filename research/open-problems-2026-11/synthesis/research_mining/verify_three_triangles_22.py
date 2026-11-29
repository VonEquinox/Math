"""Exact arithmetic for 22 distinct circular vertex images of Δ2^3.

Only integer and Fraction operations are used.  The quadratic field is
Q(sqrt(60178084561)); square roots in the output coordinates are enclosed by
rational intervals only for checking distinctness.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product,combinations
from math import isqrt

D=60178084561
SCALE=10**20
assert isqrt(D)**2!=D
n=isqrt(D*SCALE*SCALE)
DI=(F(n,SCALE),F(n+1,SCALE))

@dataclass(frozen=True)
class A:
    u:F=F(0)
    v:F=F(0)

    @staticmethod
    def cast(x):
        return x if isinstance(x,A) else A(F(x))
    def __add__(self,x):
        x=A.cast(x)
        return A(self.u+x.u,self.v+x.v)
    __radd__=__add__
    def __neg__(self):
        return A(-self.u,-self.v)
    def __sub__(self,x):
        return self+-A.cast(x)
    def __rsub__(self,x):
        return A.cast(x)+-self
    def __mul__(self,x):
        x=A.cast(x)
        return A(self.u*x.u+D*self.v*x.v,self.u*x.v+self.v*x.u)
    __rmul__=__mul__
    def __truediv__(self,x):
        x=A.cast(x)
        t=x.u*x.u-D*x.v*x.v
        return self*A(x.u/t,-x.v/t)
    def sq(self):
        return self*self
    def enc(self):
        return tuple(sorted(self.u+self.v*t for t in DI))


def sq_enc(b):
    lo,hi=b.enc()
    assert lo>0
    l=isqrt(lo.numerator*SCALE*SCALE//lo.denominator)
    u=isqrt(hi.numerator*SCALE*SCALE//hi.denominator)+1
    return F(l,SCALE),F(u,SCALE)


def mul(x,y):
    return min(a*b for a in x for b in y),max(a*b for a in x for b in y)


def div(x,y):
    assert y[0]>0
    return mul(x,(1/y[1],1/y[0]))


def apart(x,y):
    return max(x[0]-y[1],y[0]-x[1],0)


def main():
    a=A(F(5739170,3322833),-F(10,3322833))
    d=A(-F(412601,2657720),F(1,2657720))
    assert 5380*a*d+1997*a-1640==A()
    assert 4789*a*d+1160*a-4940*d-1160==A()

    uu=(F(11,10),F(3),F(13,10))
    s=tuple((u-1/u)/2 for u in uu)
    h=tuple((u+1/u)/2 for u in uu)
    D01=(h[1]-h[0])/(s[1]-s[0])
    P=1/(h[0]-s[0]*D01)
    R=(s[2]-s[1])/(h[2]-h[1])
    ph=a*P
    PX=ph.sq()+1-2*a+2*(1-a)*ph*D01
    rh=d*R
    RY=2*rh*h[1]-2*d*s[1]+rh.sq()-d.sq()+1
    px=sq_enc(PX);ry=sq_enc(RY)
    assert a.enc()[0]>0 and a.enc()[1]<1
    assert d.enc()[0]>-min(s) and d.enc()[1]<0
    # Both nontrivial Gale directions and all det[block, next block] > 0.
    AA=(A(),A(),a)
    CC=(d+1,A(F(1)),A(F(1)))
    contact=[]
    ghosts={}
    depth=[]
    all_x=[]
    for i,j,k in product(range(3),repeat=3):
        alpha=CC[k]-(1-s[j]); beta=1-AA[i]*CC[k]; gamma=1-AA[i]*(1-s[j])
        assert min(alpha.enc()[0],beta.enc()[0],gamma.enc()[0])>0
        hh=beta*h[j]+(alpha*ph if i==2 else 0)+(gamma*rh if k==0 else 0)
        assert hh.enc()[0]>0
        depth.append(hh.enc()[0])
        Xi=px if i==2 else (F(1 if i==1 else -1),)*2
        Yi=ry if k==0 else (F(1 if k==2 else -1),)*2
        xx=div(mul(alpha.enc(),Xi),hh.enc())
        all_x.append(xx)
        q=alpha.sq()*(PX if i==2 else 1)+gamma.sq()*(RY if k==0 else 1)-hh.sq()
        if q==A():
            contact.append((div(mul(alpha.enc(),Xi),hh.enc()),div(mul(gamma.enc(),Yi),hh.enc())))
        else:
            lo,hi=q.enc()
            assert lo*hi>0
            ghosts[i,j,k]=1 if lo>0 else -1
    assert all(-1<x[0]<=x[1]<1 for x in all_x)
    assert len(contact)==22
    assert len(ghosts)==5
    gaps=[max(apart(x,xp),apart(y,yp)) for (x,y),(xp,yp) in combinations(contact,2)]
    assert min(gaps)>F(1,1000)
    print(f"PASS: {len(contact)} distinct exact circular contacts")
    print("Q signs off the circle",ghosts)
    print("All homogeneous heights > 0; distinct contacts separated in a coordinate by > 1/1000")
    print("All projected x coordinates strictly between -1 and 1")


if __name__=="__main__":
    main()
