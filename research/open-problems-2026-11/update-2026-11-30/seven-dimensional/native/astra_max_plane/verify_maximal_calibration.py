from maximal_knapsack_calibration import *
from collections import Counter
from random import Random
rng=Random(2768923);sizes=[];checks=0
for v,k in [(2,2),(3,2),(4,4),(6,6),(10,12)]:
 for z in range(3):
    cs=[[rng.choice([-1,1])*rng.randint(1,v) for j in range(rng.randint(1,3))] for s in range(k)]
    a,T,ell=fixed_knapsack(v,cs);C=calibrate(a,T,ell);n=len(C['numerators']);sizes.append(n)
    for pp in (1000003,1000033):
        dm=determinant_mod(C,pp);assert dm in {C['denominator']%pp,(-C['denominator'])%pp},(n,pp,dm,C['denominator']%pp)
        assert dm!=0;checks+=1
    if v<=6:
        # Independent exact meet-in-the-middle cardinality layer, no use of the SAT-to-clause digit proof.
        h=[C['numerators'][i] for i in C['hard_indices']]
        def sums(w):
            v=Counter({(0,0):1})
            for x in w:v.update(Counter({(j+1,s+x):ct for (j,s),ct in v.items()}))
            return v
        left=sums(h[:len(h)//2]);right=sums(h[len(h)//2:]);A=sum(ct*right[ell-i,C['denominator']-s]for(i,s),ct in left.items())
        want=sum(all(any(bool(bits[abs(j)-1])==(j>0)for j in cl)for cl in cs)for bits in product((0,1),repeat=v));assert A==want
print('15 genuine CNFs; rank square dimensions',sizes,';',checks,'independent modular determinants match absolute 4Q; first 12 checked by exact subset layer versus original truth table',flush=True)
# Full maximal plane at finite rational denominators: compute ALL coefficients by integer knapsack, and recover count from its weights only.
a=list(range(1,12));T=51;ell=9;C=calibrate(a,T,ell,128);n=len(C['numerators']);d=C['denominator']
D=[Counter()for j in range(ell+1)];D[0][0]=1
for x in C['numerators']:
 for j in range(ell-1,-1,-1):
    for s,z in D[j].items():
        if s+x<=d:D[j+1][s+x]+=z
A=[r[d]for r in D];P=n*n;values=[]
for N in range(n+P,n+P+ell):values.append((N,F(N-n,N)+sum(F(A[j],j*comb(N,j))for j in range(1,ell+1))))
res=recover_layer(values,n,ell);direct=sum(1 for m in range(1<<len(a))if m.bit_count()==ell and sum(x for i,x in enumerate(a)if m>>i&1)==T)
assert res==A[ell]==direct and determinant_mod(C) in {d,1000003-d}
print('full maximal toy:',n,'positive dimensions, all raw layer counts',A,';',len(values),'exact unit-padded weights interpolated back to',res,flush=True)
