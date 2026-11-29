"""Dimension-compressed, exact rational bounds for Boolean hyperplane weight.
Usage: python near_unit_certificate.py '[["1",1000],["-10",20],["2/3",1]]'
Outputs certificates for n*(1-w), not an exact weight evaluation or novelty claim.
Repeated values may be grouped; only rational input is accepted by this utility.
The proofs allow arbitrary real coefficients. The unit threshold is exactly 1.
"""
import json,sys
from collections import Counter
from fractions import Fraction as F

def certify(rows):
 c=Counter()
 for v,m in rows:
    if type(m)!=int or m<=0:raise ValueError("multiplicities must be positive integers")
    c[F(v)]+=m
 n=sum(c.values())
 if not n:raise ValueError("dimension zero")
 t=sum(m for v,m in c.items() if v.denominator>1)
 u=sum(m for v,m in c.items() if v.denominator==1 and v>=2)
 b=t+u;N=n-b;d=Counter()
 for v,m in c.items():
    if v.denominator==1 and v<=1:d[1-int(v)]+=m
 C0=sum(h*m for h,m in d.items());D=min(N,C0)
 if C0<=N:e=d.copy();L=None
 else:
    s=0;lo=0;active=N-d[0]
    for h in sorted(k for k in d if k):
        nx=s+active*(h-lo)
        if nx>=N:
            L=lo+(N-s+active-1)//active
            break
        s=nx;active-=d[h];lo=h
    e=Counter()
    for h,m in d.items():
        e[min(h,L-1)]+=m
    r=N-sum(h*m for h,m in e.items());e[L-1]-=r;e[L]+=r
 H=N-D;S=sum(h*(h-1)*m for h,m in e.items())
 assert sum(e.values())==N and sum(h*m for h,m in e.items())==D
 basic=F(2*u+t,2);lo=basic;hi=F(n);best=None;R=F(0);J=None
 if N:
    if N==1:R=F(1);J=0
    else:
        A=F(H,N);B=F(S,2*N*(N-1))
        l=0;r=N
        while r-l>1:
            m=(l+r)//2
            if 1-A*m-B*m*(m-1)>=0:l=m
            else:r=m
        J=l;p1=F(J*(J+1),2);p2=F(J*(J+1)*(2*J+1),6);p3=p1*p1
        R=(J+1)+(B-A-F(1,N))*p1+(-B-(B-A)/N)*p2+B*p3/N
    if t:lo=max(lo,R*(1 if b==1 else F(t,2*b)))
    # Remove all exceptions plus r most negative ordinary labels as possible interlopers.
    # If residual drift is positive, without-replacement first passage has mean <= (N-r)/s.
    r=0;s=N-C0
    def test(r,s,threshold):
        nonlocal hi,best
        if s<=0 or r==N:return
        v=F((b+r)*(N-r),s)
        if v<hi:hi=v;best={'extra_deleted':r,'deleted_degrees_at_least':threshold,'remaining_length':N-r,'remaining_drift':s}
    test(r,s,None)
    for h in sorted((k for k in d if k>=2),reverse=True):
        m=d[h];r+=m;s+=(h-1)*m;test(r,s,h)
 assert 0<=lo<=hi<=n,(lo,hi)
 return {'n':n,'nonintegral':t,'integer_overshoots':u,'ordinary':N,'waterfill_level':L,'H':H,'S':S,
         'safe_prefix_cutoff':J,'birthday_path_lower_bound':str(R),'n_times_deficit_interval':[str(lo),str(hi)],
         'upper_certificate':best,'criterion_scope':'nonintegral families (t>=1); finite bounds are not exact weights'}
if __name__=='__main__':print(json.dumps(certify(json.loads(sys.argv[1]) if len(sys.argv)>1 else json.load(sys.stdin)),indent=2))
