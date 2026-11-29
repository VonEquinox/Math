"""Enumerate ALL low-mass unions, n=4..6, from direct signed subset sums, without Prüfer bounds."""
from itertools import combinations
from functools import lru_cache
from math import comb,lcm
from collections import Counter
import sys
def parts(s,k):
    if k==1: yield(s,);return
    for i in range(s+1):
        for r in parts(s-i,k-1):yield(i,)+r
def verify(n):
    N=n+1
    eps=[k*comb(n,k)for k in range(1,N)]
    W=lcm(*eps);v=[0]+[W//eps[s.bit_count()-1]for s in range(1,1<<n)]
    cap=W+2*W//n; cheap=W+W//n
    @lru_cache(200000)
    def mass(t):
        s=0
        while t:
            i=t&-t;t^=i;s+=v[i.bit_length()-1]
        return s
    idx={}
    stars=0;two=[]
    for p in parts(n-1,N):
        z=[0]*(1<<n)
        for t in range(1,1<<n):
            i=t&-t;z[t]=z[t^i]+1-p[i.bit_length()-1]
        face=sum(1<<t for t in range(1,len(z))if z[t]==1)
        assert mass(face)==W and face not in idx
        idx[face]=p
        k=sum(x>0 for x in p)
        if k==1:stars|=face
        if k==2:two.append(face)
    assert mass(stars)==cheap
    faces=list(idx)
    stack=[0];seen={0};fringe=set();hist=Counter();bounds=[W*12]*(N+2)
    while stack:
        x=stack.pop(); mask=0;count=0;nstar=0
        for j,f in enumerate(faces):
            if f&~x==0:
                count+=1; nstar+=sum(i>0 for i in idx[f])==1
                continue
            y=x|f
            if y not in seen and mass(y)<=cap:
                seen.add(y);stack.append(y)
        w=mass(x);hist[w,count]+=1
        for q in range(2,min(N+1,count)+1):bounds[q]=min(bounds[q],w)
        assert count<=N+1
        if count>=3 and w==cheap:
            assert nstar==count
        if count==N+1:
            assert nstar==N and w==cap
            fringe.add(x)
    assert all(bounds[q]==cheap for q in range(2,N+1)) and bounds[N+1]==cap
    assert fringe=={stars|f for f in two}and len(fringe)==len(two)
    print('n',n,'native unit rows',len(faces),'all low unions',len(seen),'minimum q>=3 uses only stars; q=n+2 extrema',len(fringe),'PASS',flush=True)
if __name__=='__main__':
    for n in map(int,sys.argv[1:]or ['4','5','6']):verify(n)
