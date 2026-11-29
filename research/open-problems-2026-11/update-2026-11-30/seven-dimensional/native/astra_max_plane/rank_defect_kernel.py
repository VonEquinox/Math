#!/usr/bin/env python3
"""All rank h=p+k traces of n-cube with exactly p augmented singleton hits.
No real normal enumeration. --orbits also lists frequency of labeled traces.
The potentially large dependence on k in this transparent verifier is intentional."""
from itertools import product,combinations,permutations
from functools import lru_cache
from fractions import Fraction as F
from math import comb, factorial,prod
from collections import Counter
import argparse
def comps(n,d):
    if d==1:
        yield n,
    else:
        for i in range(n+1):
            for r in comps(n-i,d-1):yield (i,)+r
def invert(M):
    n=len(M); mat=[[F(x) for x in row]+[F(i==j) for j in range(n)] for i,row in enumerate(M)]
    for i in range(n):
        h=next((h for h in range(i,n) if mat[h][i]),None)
        if h is None:return
        mat[i],mat[h]=mat[h],mat[i]
        z=mat[i][i];mat[i]=[q/z for q in mat[i]]
        for h in range(n):
            if h!=i and mat[h][i]:
                z=mat[h][i];mat[h]=[x-z*y for x,y in zip(mat[h],mat[i])]
    return [r[n:] for r in mat]
@lru_cache(None)
def alphas(D,k):
    rows=lambda B:[[(v>>j)&1 for j in range(k)] for v in B]
    for B in combinations(D,k):
        inv=invert(rows(B))
        if inv is None:continue
        out=[]
        for rhs in product((0,1),repeat=k):
            a=[sum(x*y for x,y in zip(row,rhs)) for row in inv]
            if not any(a):continue
            flags=[sum(x*y for x,y in zip(row,a)) for row in rows(D)]
            if any(x not in (0,1) for x in flags):continue
            # normalized to a common denominator for the fast hot loop
            from math import lcm
            den=lcm(*(x.denominator for x in a));an=tuple(int(x*den) for x in a)
            out.append((den,an,sum(flag==1 and 1<<v or 0 for v,flag in zip(D,flags))))
        return tuple(out)
    return ()
def canonical(p,m,pats):
    """Return intrinsic orbit signature and number of symmetries of residual block quotient."""
    m=list(m);m[0]+=1
    D=sorted((v for v,z in enumerate(m) if z),key=lambda v:m[v]);s=tuple(m[v] for v in D);B=len(D);full=(1<<B)-1
    orig=tuple((sum(1<<i for i,v in enumerate(D) if mask>>v&1),L) for mask,L in pats)
    best=None; count=0
    perms=product(*[list(permutations(i for i,sv in enumerate(s) if sv==z)) for z in dict.fromkeys(s)])
    for ords in perms:
        perm=sum(ords,());x=tuple(sorted(min((t,L),(full^t,p-L)) for mask,L in orig for t in [sum((1<<j) for j,i in enumerate(perm) if mask>>i&1)]))
        if best is None or x<best:best=x;count=1
        elif x==best:count+=1
    return (p,s,best),count*prod(factorial(z) for z in s)*factorial(p)
def kernel(n,p,k,orbits=False):
    assert n>=2 and p>=0 and k>=0 and p+k<=n
    if k==0:return Counter({F(p,n):comb(n+1,p)}),1
    weights=set(); seen=set();cnt=Counter();num=factorial(n+1)
    for m in comps(n-p,1<<k):
        D=tuple(v for v,z in enumerate(m) if z);A=alphas(D,k)
        if not A:continue
        shapes=[(den,an,mask,sum(m[v] for v in D if mask>>v&1)) for den,an,mask in A]
        for ell in product(range(p+1),repeat=k):
            pats=[];sizes=[];y=[1-L for L in ell]
            for den,an,mask,s in shapes:
                lnum=den-sum(x*z for x,z in zip(an,y))
                if lnum%den or lnum<0 or lnum>p*den:continue
                L=lnum//den
                if s+L==1 or s+L==n:break
                pats.append((mask,L));sizes.append((s+L-1,L))
            else:
                w=(p+sum(F(comb(p,L),comb(n-1,s)) for s,L in sizes))/n
                weights.add(w)
                if orbits:
                    key,aut=canonical(p,m,pats)
                    if key in seen:continue
                    seen.add(key);assert num%aut==0;cnt[w]+=num//aut
    if orbits:return cnt,len(seen)
    return sorted(weights,reverse=True),None
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('n',type=int);ap.add_argument('p',type=int);ap.add_argument('k',type=int);ap.add_argument('--orbits',action='store_true');args=ap.parse_args()
    z,no=kernel(args.n,args.p,args.k,args.orbits);print(f'n={args.n} p={args.p} k={args.k}: {len(z)} weights');print(' '.join(map(str,sorted(z,reverse=True))))
    if args.orbits:print(f'{no} orbits; {sum(z.values())} labeled traces; multiplicities:', ' '.join(f'{w}:{a}' for w,a in sorted(z.items(),reverse=True)))
