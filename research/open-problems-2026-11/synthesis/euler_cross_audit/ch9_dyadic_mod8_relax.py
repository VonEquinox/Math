"""Independent modular necessary area bound; no all-real conclusion."""
from itertools import combinations_with_replacement
from collections import Counter
from math import gcd
from argparse import ArgumentParser
def profile(v,m):
    W=[0,4953,982,371,157,100]
    cnt=[[0]*m for i in range(10)]
    cnt[0][0]=1
    for t,a in enumerate(v[:-1]):
        for j in range(t+1,0,-1):
            before=cnt[j-1]; cur=cnt[j]
            for r,x in enumerate(before):
                cur[(r+a)%m]+=x
    return cnt
def run(m):
    for e in (2,3,4) if m==16 else (2,3):
        d=(1<<e)%m
        ans=[]
        for v in combinations_with_replacement(range(m),10):
            if sum(v)%m!=2*d%m:continue
            n=sum(x&1 for x in v)
            if n<4 or n%2 or sum(x%4!=0 for x in v)<6:continue
            if e>=3 and sum(x%8!=0 for x in v)<7:continue
            if e>=4 and sum(x%16!=0 for x in v)<8:continue
            if v!=min(tuple(sorted((a*x)%m for x in v)) for a in range(1,m,2) if a*d%m==d):continue
            C=profile(v,m)
            w=[0,4953,982,371,157,100]
            counts=[sum(C[i][d] for i in range(1,10) if min(i,10-i)==j) for j in range(1,6)]
            assert counts[0]==v.count(d)
            bound0=sum(w[k]*counts[k-1] for k in range(2,6))
            if bound0+min(1,counts[0])*w[1]>=29637:ans.append((bound0+min(1,counts[0])*w[1],bound0,v,counts))
        print('m,e',m,e,'relax candidates',len(ans),'q=0',sum(t[1]>=29637 for t in ans),'maximum sample',*sorted(ans,reverse=True)[:4],sep='\n',flush=True)
if __name__=='__main__':
    parser=ArgumentParser();parser.add_argument('--m',type=int,default=8);run(parser.parse_args().m)
