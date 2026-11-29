"""Exact real 3D sevenfold coverage cut multiplicities for 13/14/15 sheets."""
from functools import lru_cache
from itertools import combinations,product
from collections import Counter
import numpy as np

E=list(combinations(range(4),2))
C=[sum(1<<(s-1)for s in range(1,8)if (s>>i^s>>j)&1)for i,j in E]
def rank(seq):
    P=257;R={}
    for a in seq:
        a=list(a)
        for j in range(4):
            x=a[j]
            if not x:continue
            if j not in R:
                r=pow(x,-1,P);R[j]=[r*v%P for v in a];break
            a=[(u-x*z)%P for u,z in zip(a,R[j])]
    return len(R)
@lru_cache(None)
def real():
    A=[tuple([1]+[s>>i&1 for i in range(3)])for s in range(8)]
    R=[]
    for h in range(1,128):
        V=[A[s]for s in range(1,8)if h>>(s-1)&1]
        k=rank(V)
        if k>3:continue
        if any(rank(V+[A[s]])==k for s in range(8)if not s or not h>>(s-1)&1):continue
        R.append(h)
    assert len(R)==39 and set(h for h in R if h.bit_count()==4)==set(C)
    return R

@lru_cache(None)
def menu():
    R=[h for h in real()if h not in C]
    return [[h for h in R if h>>s&1]for s in range(7)]

@lru_cache(maxsize=100000)
def feasible(r,n):
    if max(r)==0:return True
    if max(r)>n or sum(r)>3*n:return False
    j=max(range(7),key=lambda i:(r[i],-len(menu()[i])))
    for h in menu()[j]:
        q=tuple(max(0,d-(h>>i&1))for i,d in enumerate(r))
        if feasible(q,n-1):return True
    return False

@lru_cache(None)
def atlas(m):
    assert m in(13,14,15)
    ans=[];R=np.array([[h>>s&1 for s in range(7)]for h in C],dtype='i2')
    for v in product(range(m-10),repeat=6):
        c=sum(v)
        if c>m:continue
        r=np.maximum(0,7-np.array(v)@R)
        if feasible(tuple(map(int,r)),m-c):ans.append(v)
    return np.array(ans,dtype='i2')

@lru_cache(None)
def admits(v,m):
    return bool(np.any(np.all(atlas(m)>=np.array(v,dtype='i2'),axis=1)))

if __name__=='__main__':
    for n in (13,14,15):
        z=atlas(n)
        print(n,len(z),'true supports per cut count',dict(sorted(Counter(map(int,z.sum(axis=1))).items())))
