#!/usr/bin/env python3
from near_weight_decider import decide
from fractions import Fraction as F
from collections import Counter
from itertools import combinations_with_replacement
from random import Random
from math import factorial
from sys import argv
def direct(c):
 n=len(c);v=[F(0)]*(1<<n);den=factorial(n);num=0
 for m in range(1,1<<n):
    f=m&-m;v[m]=v[m^f]+c[f.bit_length()-1]
    if v[m]==1:
        j=m.bit_count();num+=factorial(j-1)*factorial(n-j)
 return F(num,den)
def check(x,rs):
 global ct
 w=direct(x);n=len(x)
 for r in rs:
    z=decide(x,r);assert z['near']==(n*(1-w)<=r),(x,w,r,z)
    if 'exact_weight' in z:assert F(z['exact_weight'])==w,(x,w,r,z)
    c[z['certificate']]+=1;ct+=1
ct=0;c=Counter();R=Random(812993)
for n in range(1,7):
 for x in combinations_with_replacement(list(map(F,(-9,-2,-1,0,1,2,8)))+[F(1,2),F(3,2)],n):
  check(x,[F(n*(1-direct(x))),F(n,3),F(1,2)])
for n in range(2,12):
 for i in range(15):
    pool=[F(-10000),F(-2),F(-1),F(0),F(1),F(2),F(10**40+7,10**36+3),F(-10**40+7,10**36+3),F(6,7)]
    x=[R.choice(pool) for j in range(n)];check(x,[2,F(n,2)])
print(f'{ct} decisions including exact-boundary tests passed; certificates:',dict(c))

# Large exact-by-inspection examples for both structural rejection mechanisms.
for P,Q,Z,A,R,cert in [(20,10,20,100,3,'giant-negative-gaps'),(15,18,7,15,3,'descending-record-gaps')]:
 x=[1]*P+[-A]*Q+[0]*Z;v=decide(x,R);assert not v['near'] and v.get('certificate_id')==cert and len(x)*(1-F(P,P+Q))>R,(x,v)
 print('analytic guard witness',len(x),'exact weight',F(P,P+Q),v)
