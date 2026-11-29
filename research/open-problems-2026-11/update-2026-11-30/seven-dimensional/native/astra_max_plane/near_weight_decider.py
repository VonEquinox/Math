#!/usr/bin/env python3
"""Provably FPT exact near-one decision for a binary-rational normalized Boolean hyperplane.
Examples: python near_weight_decider.py --r 2 1 1 -1 -1
          python near_weight_decider.py --r 3 --file rational-coefficients.txt
An early NO certificate need not evaluate the full weight by exponential subset enumeration."""
from fractions import Fraction as F
from math import factorial
from collections import Counter
from itertools import chain
import argparse,json
def decide(coeff,r):
    c=list(map(F,coeff));r=F(r);n=len(c)
    if n<1 or r<0:raise ValueError('positive dimension and nonnegative deficit threshold required')
    p=c.count(F(1));b=sum(x.denominator!=1 or x>=2 for x in c)
    if b>2*r:return dict(near=False,certificate='first-step (sharper combined test below)',n=n,observed=b,limit=str(2*r))
    t=sum(x.denominator!=1 for x in c);u=b-t
    if F(t,2)+u>r:return dict(near=False,certificate='fractional/overshoot rotation bound',n=n,observed=str(F(t,2)+u),limit=str(r))
    aug=c+[2-sum(c)]
    if all(x.denominator==1 and x<=1 for x in aug):return dict(near=True,exact_weight='1',certificate='integral unit trace',n=n)
    pg=aug.count(F(1))
    if n*(1-max(F(1,2),F(pg,pg+1)))>r:return dict(near=False,certificate='augmented singleton stability',n=n,p=pg,deficit_lower=str(n*(1-max(F(1,2),F(pg,pg+1)))),limit=str(r))
    exceptional=[];ordinary=[];q=0
    for x in c:
        if x.denominator!=1 or x>=2:exceptional.append(x)
        elif x< -p:q+=1;exceptional.append(x)
        else:ordinary.append(int(x))
    # Reversal plus the exact without-replacement two-giant record potential.
    hh=max(0,b-1)
    phi=2+F(3*hh,q+1)+F(hh*(hh-1),(q+1)*(q+2))
    qbound=min(r+2*b*b,r+b*phi,r+3*b,r+(u+F(t,2))*(phi-1),4*r)
    if q>qbound:return dict(near=False,certificate='giant negative gaps: cyclic quadratic plus linear marked sparse-tail capacity',certificate_id='giant-negative-gaps',n=n,p=p,b=b,giants=q,limit=str(qbound))
    d=max(0,-sum(ordinary));lim=2*p*(r+1+2*b*(len(exceptional)+1))
    if d>lim:return dict(near=False,certificate='periodic descending record gaps',certificate_id='descending-record-gaps',n=n,p=p,b=b,giants=q,ordinary_deficit=d,limit=str(lim))
    # DP only on bounded integer ordinary sums and subset cardinality.
    a=[Counter() for _ in range(len(ordinary)+1)];a[0][0]=1
    for i,x in enumerate(ordinary):
        for j in range(i,-1,-1):
            for s,v in a[j].items():a[j+1][s+x]+=v
    fac=[1]
    for i in range(1,n+1):fac.append(fac[-1]*i)
    weights=[0]+[fac[j-1]*fac[n-j] for j in range(1,n+1)]
    # Dynamic multiplicities grouped by (size,rational sum) on the small core.
    ex=Counter({(0,F(0)):1})
    for x in exceptional:
        ex.update(Counter({(j+1,s+x):v for (j,s),v in ex.items()}))
    lo=sum(min(0,x) for x in ordinary);hi=p
    num=0
    for (j,s),v in ex.items():
        target=1-s
        if target.denominator!=1 or not lo<=target<=hi:continue
        target=int(target);num+=v*sum(weights[j+k]*z.get(target,0) for k,z in enumerate(a))
    w=F(num,fac[-1]);return dict(near=n*(1-w)<=r,exact_weight=str(w),certificate='exact ordinary sum/count DP + exceptional subset aggregation',n=n,p=p,b=b,giants=q,ordinary_sum_range=[lo,hi],exceptional_slots=len(exceptional),exceptional_states=len(ex),weight_deficit_scaled=str(n*(1-w)))
if __name__=='__main__':
    pa=argparse.ArgumentParser(description=__doc__);pa.add_argument('--r',required=True);pa.add_argument('coeff',nargs='*');pa.add_argument('--file');a=pa.parse_args()
    vals=a.coeff+((open(a.file).read().replace(',',' ').split()) if a.file else []);print(json.dumps(decide(vals,a.r),ensure_ascii=False,indent=2))
