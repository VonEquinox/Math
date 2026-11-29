from itertools import combinations
from math import comb,lcm,gcd
from fractions import Fraction as Q
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form

def comps(d,k):
    if k==1:
        yield (d,)
    else:
        for t in range(d+1):
            for y in comps(d-t,k-1): yield (t,)+y

for n in range(1,7):
    sets=[tuple(i for i in range(n) if v>>i&1) for v in range(1,1<<n)]
    cols=list(comps(n-1,n+1))
    A=Matrix([[int(sum(x[i] for i in s)==len(s)-1) for x in cols] for s in sets])
    S=smith_normal_form(A,domain=ZZ)
    ds=[abs(int(S[i,i])) for i in range(len(sets))]
    assert ds==[1]*(len(sets)-1)+[lcm(*range(1,n+1))],(n,ds)
    w=[Q(1,n*comb(n-1,len(s)-1)) for s in sets]
    assert all(sum(w[i]*A[i,j] for i in range(len(w)))==1 for j in range(len(cols)))
    print('full incidence matrix',n, A.shape,'cyclic index',ds[-1],flush=True)

for n in range(1,7):
    masks=range(1,1<<n)
    stars=sorted(set(tuple(0 if not m>>j&1 else 1-t if j==i else 1 for j in range(n))
       for m in masks for i in range(n) if m>>i&1 for t in range(m.bit_count())))
    A=Matrix([[int(sum(a[i] for i in range(n) if v>>i&1)==1) for a in stars] for v in masks])
    S=smith_normal_form(A,domain=ZZ)
    ds=[abs(int(S[i,i])) for i in range(len(masks))]
    assert ds==[1]*(len(masks)-1)+[lcm(*range(1,n+1))],(n,ds)
    w=[Q(1,n*comb(n-1,v.bit_count()-1)) for v in masks]
    assert all(sum(w[i]*A[i,j] for i in range(len(w)))==1 for j in range(len(stars)))
    print('one-star incidence matrix',n,A.shape,'cyclic index',ds[-1],flush=True)

for n in range(1,101):
    qs=sorted(set(n*comb(n-1,j) for j in range(n)))
    ds=[1]
    for q in qs: ds.append(lcm(ds[-1],q))
    assert ds[-1]==lcm(*range(1,n+1))
    cap=sum(Q(ds[j+1]//ds[j]-1,q) for j,q in enumerate(qs))
    assert cap<2 and cap-Q(n-1,n)<=Q(2,n),(n,cap)
    L=ds[-1]
    for a in set(range(min(100,L)))|{(17**i+i)%L for i in range(32)}:
        rem=Q(a,L); value=Q(0)
        for j in reversed(range(len(qs))):
            d,nd=ds[j:j+2];q=qs[j]
            mod=nd//d
            if mod==1: continue
            z=(int(rem*nd)*pow(nd//q,-1,mod))%mod
            value+=Q(z,q);rem=(rem-Q(z,q))%1
        assert rem==0 and value%1==Q(a,L) and value<=cap
print('mixed-radix arithmetic verified for n=1,...,100',flush=True)
