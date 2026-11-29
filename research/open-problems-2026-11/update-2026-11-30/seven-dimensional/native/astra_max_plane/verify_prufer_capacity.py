#!/usr/bin/env python3
"""Exhaust every labelled Prüfer word up to n=6; use raw integer split counts."""
from collections import Counter, defaultdict
from itertools import product, combinations
from math import comb, factorial
from random import Random
from argparse import ArgumentParser


def decode(word, N):
    ds=[1]*N
    for i in word: ds[i]+=1
    a=tuple(2-x for x in ds); edges=[[] for _ in range(N)]
    for j in word:
        i=ds.index(1); ds[i]-=1; ds[j]-=1
        edges[i].append(j); edges[j].append(i)
    i,j=(u for u in range(N) if ds[u]==1)
    edges[i].append(j); edges[j].append(i)
    par={0:-1}; order=[0]
    for i in order:
        for j in edges[i]:
            if j!=par[i]: order.append(j); par[j]=i
    bit=[0]+[1<<i for i in range(N-1)]
    for i in reversed(order[1:]): bit[par[i]]|=bit[i]
    return a,sorted(bit[1:])


def cb(k,j): return comb(k,j) if 0<=j<=k else 0


def run(n,eq_cutoff):
    N=n+1; unit=factorial(n); # one raw split has mass raw[s]/n!
    V=range(1,1<<n); F=[factorial(i) for i in range(N+1)]
    raw={s:F[s.bit_count()-1]*F[n-s.bit_count()] for s in V}
    joint={}; rank={}
    for i,j in combinations(V,2):
        if i&j==0:
            x=i.bit_count(); z=j.bit_count()
        elif i&j==i:
            x=i.bit_count(); z=N-j.bit_count()
        elif i&j==j:
            x=j.bit_count(); z=N-i.bit_count()
        else: continue
        y=N-x-z; assert min(x,y,z)>0
        joint[i,j]=F[x-1]*F[y]*F[z-1]
    stat=defaultdict(lambda:[0,Counter(),Counter()])
    for w in product(range(N),repeat=N-2):
        a, splits=decode(w,N)
        row=stat[a]; row[0]+=1; row[1].update(splits); row[2].update(combinations(splits,2))
    truths={}
    for a,(total,ones,twos) in stat.items():
        # Regenerate each truth directly from native dot products.
        U=[s for s in V if sum(a[i+1] for i in range(n) if s>>i&1)==1]
        A=sum(1<<s for s in U); truths[A]=a
        assert set(ones)==set(U) and sum(raw[s] for s in U)==unit
        assert all(ones[s]*unit==total*n*raw[s] for s in U)
        assert all(twos[i,j]*F[N-2] == total*joint.get((i,j),0)
                   for i,j in combinations(U,2))
        assert sum(twos.values()) == total*cb(n,2)
    eq=0
    masks=list(truths)
    if n<=eq_cutoff:
        for u,A in enumerate(masks):
            for B in masks[u:]:
                C=A&B
                S=[s for s in V if C>>s&1]
                w=sum(raw[s] for s in S)
                assert n*w>=unit
                sharp=(n*w==unit); eq+=sharp
                assert sharp==all((i,j) not in joint for i,j in combinations(S,2))
    def mixed(A,Blist):
        m=len(Blist); q,r=divmod(m,n)
        h={s:sum((B>>s)&1 for B in Blist) for s in V if A>>s&1}
        numerator=sum(raw[s]*v for s,v in h.items()); q1,r1=divmod(numerator,unit)
        assert numerator*n>=m*unit
        for l in range(1,min(6,m)+1):
            t=sum(raw[s]*cb(v,l) for s,v in h.items())
            assert t*n >= unit*(n*cb(q,l)+r*cb(q,l-1))
            assert t>=unit*cb(q1,l)+r1*cb(q1,l-1)
        return h
    rng=Random(12703+n)
    for _ in range(300):
        m=rng.randint(1,4*n+1); mixed(rng.choice(masks),rng.choices(masks,k=m))
    A=sum(1<<(1<<i) for i in range(n))
    Bs=[sum(1<<s for s in V if s>>i&1) for i in range(n)]
    for m in range(1,4*n+1):
        h=mixed(A,[Bs[j%n] for j in range(m)])
        for l in range(1,m+2):
            q,r=divmod(m,n); t=sum(raw[s]*cb(v,l) for s,v in h.items())
            assert t*n==unit*(n*cb(q,l)+r*cb(q,l-1))
    assert len(stat)==len(truths)==comb(2*N-3,N-1)
    print(f'n={n}: {N**(N-2)} labelled trees; {len(stat)} degree types; '
          f'{len(joint)} compatible split pairs; sharp unit-plane pairs='+
          (str(eq) if n<=eq_cutoff else 'not exhaustively tested')+'; PASS',flush=True)

if __name__=='__main__':
    p=ArgumentParser(); p.add_argument('--max-n',type=int,default=6)
    p.add_argument('--eq-cutoff',type=int,default=6); a=p.parse_args()
    for n in range(1,a.max_n+1): run(n,a.eq_cutoff)
