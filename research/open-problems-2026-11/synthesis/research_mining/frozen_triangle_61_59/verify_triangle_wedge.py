"""Exact certificates for the triangle recurrence and a 19-contact example.

Wedge geometry and the two-block base projection are justified in the proof.
The main arithmetic uses Fraction. The unrestricted 19-contact example uses
one quadratic radical, but its existence is proved by a positive discriminant;
projected heights and the distinguishing projected y values are rational.
"""
from fractions import Fraction as F
from itertools import combinations
from verify_circle_doubling import base_points, squared


def boost(points):
    for n in range(len(points)+1):
        a,b=F(1-n*n,1+n*n),F(2*n,1+n*n)
        rot=[(a*x-b*y,b*x+a*y) for x,y in points]
        if min(x for x,y in rot)>-1:
            break
    else:
        raise ValueError("unable to find a positive boost for these points")
    n=2
    while F(n*n-1,n*n+1)<=-min(x for x,y in rot):
        n*=2
    t,v=F(n*n-1,n*n+1),F(2*n,n*n+1)
    return [((x+t)/(1+t*x),v*y/(1+t*x)) for x,y in rot]


def chord(P,Q):
    px,py=P;qx,qy=Q
    kx,ky=py-qy,qx-px
    k0=kx*px+ky*py
    return k0,kx,ky


def triple_disk(points):
    points=boost(points)
    at=sorted(set(p for p in points if squared(p)==1),key=lambda p:p[1])
    body=[p for p in points if squared(p)<1]
    old=set((m*x,y) for x,y in points for m in (1,-1))
    k0,kx,ky=chord(*at[:2])
    L=lambda p:kx*p[0]+ky*p[1]-k0
    assert all(L(p)*L(at[2])>0 for p in at[2:])
    d=1 if L(at[2])<0 else -1
    n=4
    while True:
        b_s=-kx+F(d,n)
        den=b_s*b_s+ky*ky-k0*k0
        n*=2
        if den<=0:continue
        alpha=(b_s+kx)/den
        a,b,c=alpha*k0,alpha*b_s,alpha*ky
        if min(1+2*x*a for x,y in points)<=0:continue
        third=[((-x+2*x*b)/(1+2*x*a),(y+2*x*c)/(1+2*x*a)) for x,y in points]
        touched=set(p for p in third if squared(p)==1)
        if len(touched-old)!=2 or any(squared(p)>1 for p in third):continue
        return list(old)+third


def outside_19(c=-100):
    X=[(F(1,2),-F(1,2),F(0)),(F(5,8),-F(1,2),F(3,8)),(F(5,6),-F(1,2),F(2,3))]
    r=F(c+3,c*c-8)
    Ts=[(F(0),F(0),F(0)),(F(0),F(1),F(0)),(3*r,c*r,r)]
    assert r<0 and all(h+F(1,4)>0 for h,x,y in Ts)
    pts=[]
    for h,x,y in Ts:
        for h0,x0,y0 in X:
            z,w=(y+y0)/(h+h0),-(x+x0)/(h+h0)  # clockwise rotation
            pts.append(((z+F(3,5))/(1+F(3,5)*z),F(4,5)*w/(1+F(3,5)*z)))
    at=pts[:-1];g=pts[-1]
    assert all(x>0 for x,y in pts)
    assert len(set(at))==8 and all(squared(p)==1 for p in at)
    assert squared(g)>1
    k0,kx,ky=chord(*pts[:2])
    L=lambda p:kx*p[0]+ky*p[1]-k0
    alpha=-(squared(g)-1)/(4*g[0]*L(g))
    a,c=alpha*k0,alpha*ky
    D=1-4*(c*c-a*a-alpha*kx)
    assert D>0
    assert all(1+2*x*a>0 for x,y in pts)
    # The y values of the three new contacts don't depend on which real
    # root for b is used, and distinguish all three from the old contacts.
    yy=[(y+2*x*c)/(1+2*x*a) for x,y in (at[0],at[1],g)]
    assert len(set(yy))==3 and set(yy).isdisjoint(y for x,y in at)
    return D,yy


if __name__=="__main__":
    pts=base_points()  # a rational eight-contact two-triangle base
    for k in range(2,7):
        n=len(set(p for p in pts if squared(p)==1))
        assert n==5*2**(k-1)-2 and all(squared(p)<=1 for p in pts)
        print(f"k={k}: {n} circular points, all points in disk")
        if k<6:pts=triple_disk(pts)
    D,y=outside_19()
    print("Unrestricted three-triangle example: 19 distinct fixed unit-circle images")
    print("Quadratic discriminant",D)
    print("Three new y coordinates",y)
