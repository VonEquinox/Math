from paired_partition_counter import count,fixed_m,padding_coefficients,falling
from verify_paired_multipartition import compositions,partitions,subsetsums
from math import factorial,prod,comb
from random import Random
rng=Random(20261128)
def brute(rows):
    n=len(rows[0]);m=n-sum(rows[0]);V=[subsetsums(R)for R in rows]
    return sum(prod(factorial(S.bit_count()-1)for S in P)for P in partitions(n,m)if all(R[S]==S.bit_count()-1 for R in V for S in P))
k=0
for n in range(2,7):
    for m in range(1,n+1):
        E=n-m;D=list(compositions(E,n))
        for t in [1,2,3,4]:
            for _ in range(2):
                rs=[rng.choice(D)for _ in range(t)]
                v=brute(rs);assert v==count(rs)==fixed_m(rs)
                co=padding_coefficients(rs)
                for j in range(4):
                    assert sum(w*falling(j,i)for i,w in co.items())==count(rs,j)==brute([r+(0,)*j for r in rs])
                k+=1
print(k,'raw 1..4-row inputs, direct partitions vs fixed-m and sparse-port engines; padding at +0,+1,+2,+3 PASS',flush=True)
def triples(X):
    if not X:return 1
    from itertools import combinations
    return sum(triples([x for j,x in enumerate(X) if j not in sel])for u,v in combinations(range(1,len(X)),2)
               if sum(X[j]for j in (0,u,v))==B for sel in ((0,u,v),))
for A in ([2]*6,[4,4,4,4,4,6],[13,14,21,15,16,17],[3,3,3,3,3,3,3,3,3]):
    h=len(A)//3;B=sum(A)//h;E=h*B;n=E+2;D=n-4*h;assert min(A)>B/4 and max(A)<B/2
    p=list(A)+[0]*(h+D);q=[0]*(3*h)+[B]*h+[0]*D
    r=E-3*h;sol=triples(list(A));target=factorial(h)*falling(B,3)**h*sol
    v=padding_coefficients([p,q]).get(r,0);assert v==target
    # Recover from the permitted oracle values alone, using finite differences.
    v=sum((-1)**(r-t)*comb(r,t)*count([p,q],t)for t in range(r+1))//factorial(r)
    assert v==target
    print('3-partition:',A,'B',B,'# unordered labelled triples',sol,'degree test',r,'exact leading coefficient',v,flush=True)
