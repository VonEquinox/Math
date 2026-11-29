"""Exact native derivatives at all N-th roots, by integer coefficient reduction."""
from math import comb
from collections import defaultdict
import sys
def get(a):
    N=a*a-1
    out=defaultdict(int); out[0,0]=1
    for k in range(a):
        for l in range(a-k):
            for u in range(k+1):
                for v in range(l+1):
                    i=u+1;j=v+1;p=a*i-j;q=a*j-i
                    assert p>=0 and q>=0 and p+q<=N
                    out[p,q]-=(-1)**(u+v)*comb(k,u)*comb(l,v)
    return {k:v for k,v in out.items() if v}
def powers(a):
    N=a*a-1; B=get(a); assert B[0,0]==1 and max(p+q for p,q in B)==N
    test=0;high=False
    for d in range(a+1):
        for i in range(d+1):
            j=d-i;sums=defaultdict(int)
            for (p,q),c in B.items():
                if p>=i and q>=j:
                    sums[(p-i+a*(q-j))%N]+=c*comb(p,i)*comb(q,j)
            nonzero=any(sums.values())
            if d<a: assert not nonzero;test+=1
            else: high|=nonzero
    assert high
    print(f'a={a}: {N} actual points, separator deg={N}, white value 1, {test} all-zero derivative levels, exact order {a}')
if __name__=='__main__':
    for a in range(2,int(sys.argv[1]) +1 if len(sys.argv)>1 else 18):
        powers(a)
