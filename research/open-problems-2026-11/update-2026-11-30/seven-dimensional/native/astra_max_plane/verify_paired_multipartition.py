#!/usr/bin/env python3
"""All coefficient pairs up to simultaneous relabelling in small N, plus raw port matchings."""
from functools import lru_cache
from itertools import combinations,permutations
from math import factorial,prod,comb
from fractions import Fraction
from random import Random
from argparse import ArgumentParser

def compositions(s,n):
    for cuts0 in combinations(range(n+s-1),n-1):
        cuts=(-1,)+cuts0+(n+s-1,);yield tuple(b-a-1 for a,b in zip(cuts,cuts[1:]))

@lru_cache(None)
def partitions(n,m):
    if n==m==0:return ((),)
    if m==0 or n<m:return ()
    z=1<<(n-1)
    ans=[p+(z,) for p in partitions(n-1,m-1)]
    for p in partitions(n-1,m):
        ans.extend(p[:j]+(z|c,)+p[j+1:] for j,c in enumerate(p))
    return tuple(ans)

def subsetsums(v):
    h=[0]*(1<<len(v))
    for s in range(1,len(h)):
        b=s&-s;h[s]=h[s-b]+v[b.bit_length()-1]
    return h

def raw(p,q,m):
    n=len(p);e=sum(p);Q=subsetsums(q);P=subsetsums(p)
    return sum(prod(factorial(s.bit_count()-1) for s in pi)
        for pi in partitions(n,m) if all(P[s]==Q[s]==s.bit_count()-1 for s in pi))

def ports(p,q,m):
    n=len(p);E=sum(p);ins=[i for i,v in enumerate(p) for _ in range(v)]
    outs=[i for i,v in enumerate(q) for _ in range(v)];z=0;cy=0
    for perm in permutations(range(E)):
        head=list(range(n))
        def root(x):
            while head[x]!=x:head[x]=head[head[x]];x=head[x]
            return x
        for u,v in zip(outs,(ins[j] for j in perm)):head[root(u)]=root(v)
        names=[root(i) for i in range(n)];roots=sorted(set(names))
        d=tuple(sum(1-p[i] for i in range(n) if names[i]==s) for s in roots)
        cy+=len(roots)>m
        z+=ng(tuple(sorted(d)),m)
    return z,cy

@lru_cache(None)
def ng(d,m):
    t=subsetsums(d)
    return sum(all(t[s]==1 for s in pi) for pi in partitions(len(d),m))

def run(n):
    rng=Random(3119+n)
    for m in range(1,n+1):
        if m==1 and n>8:continue
        E=n-m;vec=list(compositions(E,n));types=[p for p in vec if sorted(p)==list(p)]
        tot=0;least=second=None;upper=set();sharp=0;seen=0
        Qs={q:subsetsums(q) for q in vec};oc=[i.bit_count()-1 for i in range(1<<n)]
        Ps=partitions(n,m);wp=[prod(factorial(oc[s]) for s in pi) for pi in Ps]
        # Boolean hit signatures indexed by the balanced partitions of the first row are sufficient.
        for p in types:
            P=Qs[p];cand=[(pi,w) for pi,w in zip(Ps,wp) if all(P[s]==oc[s] for s in pi)]
            assert sum(w for pi,w in cand)==factorial(n-1)//factorial(m-1)
            for q in vec:
                # select one representative for permutations preserving p
                if any(p[j]==p[j+1] and q[j]>q[j+1] for j in range(n-1)):continue
                Q=Qs[q];v=sum(w for pi,w in cand if all(Q[s]==oc[s] for s in pi))
                tot+=1;F=factorial(E);sharp+=v==F
                assert v>=F and ((v==F)==(m==1 or (all(a*b==0 for a,b in zip(p,q)) and min(max(p),max(q))<=1)))
                if p!=q and m>=2:
                    sup=sum(x>0 or y>0 for x,y in zip(p,q))
                    w=Fraction(v*factorial(m-1),factorial(n-1));upper.add(w)
                    assert w<=Fraction(E,n-1) and ((w==Fraction(E,n-1))==(sup==2))
                    if sup>=3: assert w<=Fraction(E-1,n-2)
                if v>F:second=v if second is None else min(second,v)
                if m>=2 and v>F:
                    rate=Fraction(1,E) if E<2 else min(Fraction(1,E),Fraction(2,E*(E-1)))
                    assert Fraction(v,F)>=1+(m-1)*rate
        if m>=2 and E>=1:
            u=sorted(upper,reverse=True);assert u[0]==Fraction(E,n-1)
            if E>=2:assert u[1]==Fraction(E-1,n-2)
            gam=Fraction(1,E) if E==1 else min(Fraction(1,E),Fraction(max(1,E-m-1),comb(E,2)))
            assert second == factorial(E)*(1+(m-1)*gam), (n,m,second,gam)
        if n<=7:
            tests={(rng.choice(vec),rng.choice(vec)) for j in range(8)}
            for p,q in tests:
                v,cy=ports(p,q,m);assert raw(p,q,m)==v and v>=factorial(E)+(m-1)*cy;seen+=1
        print('N',n,'m',m,'pairs',tot,'sharp types',sharp,'next raw F',second,'E!',factorial(E),'port checks',seen,flush=True)

if __name__=='__main__':
    a=ArgumentParser();a.add_argument('--max-n',type=int,default=7);x=a.parse_args()
    for n in range(1,x.max_n+1):run(n)
