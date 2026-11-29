from itertools import combinations_with_replacement as multi
from math import factorial
from fractions import Fraction as F
from functools import lru_cache
from verify_paired_multipartition import partitions,subsetsums
def classification(v,h):
    V=[x for x in v if x!=0]
    return all(2*x%h==0 and (x<=0 or 2*x==h or x==h)for x in V)
def main():
    tests=eq=grid=0
    for N in range(3,10):
        for m in range(2,N+1):
            pi=list(partitions(N,m));D=factorial(N-1);weights=[]
            for P in pi:
                f=factorial(m-1)
                for b in P:f*=factorial(b.bit_count()-1)
                weights.append(f)
            for h in range(1,5):
                for v in multi(range(-3,1+2*h),N):
                    if sum(v)!=m*h or v.count(h)>1:continue
                    z=subsetsums(v);W=F(sum(f for P,f in zip(pi,weights)if all(z[b]==h for b in P)),D)
                    assert W<=F(1,2**(m-1)),(v,h,W)
                    if m>=3:
                        hit=W==F(1,2**(m-1));assert hit==classification(v,h),(v,m,h,W);eq+=hit
                    tests+=1
                    for L in range(1,6):
                        def bad(x):return L*x%h or L*x>h
                        ex=[x for x in v if bad(x)]
                        if not ex or len(ex)==1 and ex[0]<=h:
                            assert W==F(1,L**(m-1)),(v,m,h,L,W)
                            grid+=1
        print('N=%d cumulative: %d no-singleton-family bounds, %d m>=3 equality cases, %d exact ruled lattice tests PASS'%(N,tests,eq,grid),flush=True)
if __name__=='__main__':main()
