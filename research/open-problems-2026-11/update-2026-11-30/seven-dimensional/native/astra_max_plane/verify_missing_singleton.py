from itertools import combinations_with_replacement,permutations
from fractions import Fraction
from math import comb,factorial
from collections import Counter
from random import Random
from verify_paired_multipartition import partitions,subsetsums
rng=Random(42671);wtests=0;ptests=0
for n in range(1,9):
    for c in combinations_with_replacement([-4,-2,-1,0,1,3,4,6],n): # common denominator 2, target numerator 2
        A={(0,0):1}
        for d in c:
            for (k,z),h in A.copy().items():A[k+1,z+d]=A.get((k+1,z+d),0)+h
        w=sum(Fraction(A.get((k,2),0),k*comb(n,k))for k in range(1,n+1))
        assert w<=Fraction(1,2);wtests+=1
    if n<=7:
        for _ in range(35):
            c=rng.choices([-7,-4,-1,0,1,3,4,6],k=n);a=b=0
            for P in permutations(c):
                u=v=None;s=0
                for t in P:
                    s+=t
                    if s>0:u=s;break
                s=0
                for t in reversed(P):
                    s+=t
                    if s<0:v=s;break
                a+=(u==2);b+=(u is not None and u>2 and v is not None and u+v==2)
            assert a==b;ptests+=1
print('raw no-singleton coefficient multisets',wtests,'exact upper bound; independent whole permutation first/last strict-ladder laws',ptests,'PASS')
j=0
for N in range(2,10):
    for m in range(2,N+1):
        for _ in range(12):
            C=rng.choices([-4,-1,0,1,3,4],k=N-1)
            C+=[2*m-sum(C)];A=subsetsums(C);Pi=partitions(N,m)
            w=sum(__import__('math').prod(factorial(s.bit_count()-1)for s in pi)for pi in Pi if all(A[s]==2 for s in pi))
            assert w*(1<<(m-1))*factorial(m-1)<=factorial(N-1);j+=1
print(j,'raw augmented multi-block systems, mixed reals with at most one unit coefficient: exponential weight bound PASS')

flow=eq=0
for n in range(2,9):
    for C in combinations_with_replacement([-4,-3,-2,-1,0,2,3,4,5],n):
        P=[i for i in C if i>0];Q=[-i for i in C if i<0]
        if not P or not Q:continue
        L=min(P);b=max(Q)
        X={(0,0):1}
        for v in C:
            for (k,z),t in X.copy().items():X[k+1,z+v]=X.get((k+1,z+v),0)+t
        o=sum(X.get((k,1),0)*factorial(k-1)*factorial(n-k) for k in range(1,n+1));fac=factorial(n)
        assert o*(1+(L-1+b-1)//b)<=fac,C;flow+=1
        if b==1:
            assert (o*L==fac)==(len(set(P))==1 and sum(C)==1),C;eq+=1
print(flow,'integer bounded-jump coefficient multisets; exact skip-free equality criterion on',eq,'PASS')
