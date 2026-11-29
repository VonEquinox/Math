#!/usr/bin/env python3
"""Independent exact spectrum-max comparisons to rank-type kernel; easy direct graph checks."""
from fractions import Fraction as F
from math import comb
from rank_defect_kernel import kernel
def target(n,p,k):
    h=p+k;Q=max((k+1)**2//4,k*(k-1)//2);star=max(p*k,Q)
    W=max(F(p,n-k),F(p,n)+F(Q,n*(n-1)))
    Cp=max(2,2*p,p*(p-1))
    certified=n>=5 and n>2*h+1 and n-2>min(2*(2**(h-1)-p-star+1),(2**k-1)*Cp)
    return W,certified
tests=[(n,p,k) for k in (1,2) for p in range(5) for n in range(max(6,k+p+1),min(25,max(12,4*p*p+2)))]+[(n,0,3) for n in (6,8,9,11)]+[(n,1,3) for n in (8,10,11,12)]
ct=above=small=excepts=0
for n,p,k in tests:
    ct+=1;W,certified=target(n,p,k);values,_=kernel(n,p,k);actual=max(values)
    if certified:
        assert W==actual,(n,p,k,W,actual);above+=1
    else:
        small+=1
        if W!=actual:excepts+=1
    if k==3 or (certified and n==max(x for x,q,j in tests if q==p and j==k)):print(n,p,k,'derived=',W,'actual=',actual,'guaranteed=',certified,flush=True)
print(f'{ct} exact strata: {above} above sufficient bound, all agree; {small} outside guarantee, {excepts} disagreements.',flush=True)
