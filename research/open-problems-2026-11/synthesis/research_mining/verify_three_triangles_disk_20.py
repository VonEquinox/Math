"""Rational interval verification of a disk-contained 20-contact Δ2^3."""
from fractions import Fraction as F
from itertools import product,combinations
from verify_three_triangles_22 import A,sq_enc,mul,div,apart


def main():
    uu=F(21,20),F(11,10),F(13,10)
    s=[(u-1/u)/2 for u in uu]
    h=[(u+1/u)/2 for u in uu]
    a,d=F(21,50),-F(1,50)
    D01=(h[1]-h[0])/(s[1]-s[0])
    D02=(h[2]-h[0])/(s[2]-s[0])
    p=a/(h[0]-s[0]*D01)
    r=d/D02
    X=p*p+1-2*a+2*(1-a)*p*D01
    Y=1+2*r*h[0]-2*d*s[0]+r*r-d*d
    px=sq_enc(A(X)); ry=sq_enc(A(Y))
    AA=(F(0),F(0),a)
    CC=(1+d,F(1),F(1))
    contact=[]
    ghosts=[]
    for i,j,k in product(range(3),repeat=3):
        Aalpha=CC[k]-(1-s[j]); Bbeta=1-AA[i]*CC[k]; Cgamma=1-AA[i]*(1-s[j])
        assert min(Aalpha,Bbeta,Cgamma)>0
        H=Bbeta*h[j]+(Aalpha*p if i==2 else 0)+(Cgamma*r if k==0 else 0)
        assert H>0
        Xi=px if i==2 else (F(1 if i==1 else -1),)*2
        Yi=ry if k==0 else (F(1 if k==2 else -1),)*2
        q=Aalpha*Aalpha*(X if i==2 else 1)+Cgamma*Cgamma*(Y if k==0 else 1)-H*H
        assert q<=0
        if q==0:
            contact.append((div(mul((Aalpha,)*2,Xi),(H,)*2),div(mul((Cgamma,)*2,Yi),(H,)*2)))
        else:
            ghosts.append((i,j,k))
    assert len(contact)==20 and len(ghosts)==7
    sep=min(max(apart(x,xp),apart(y,yp)) for (x,y),(xp,yp) in combinations(contact,2))
    assert sep>F(1,10000)
    print("PASS: 20 distinct circular points; seven other images strictly inside")
    print("Strict interior labels",ghosts)
    print("All homogeneous heights positive; distinct contacts separated in a coordinate by > 1/10000")


if __name__=="__main__":
    main()
