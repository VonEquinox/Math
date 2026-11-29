"""Independent labelled permutation, matching and subset tests for (6)-(9)."""
from itertools import permutations,combinations_with_replacement
from collections import Counter
from fractions import Fraction as F
from math import factorial,perm
from functools import lru_cache
def edge_counts(d):
    n=len(d);s=[0]*(n+1);s[0]=1
    for x in d:
        for j in range(n,0,-1):s[j]+=x*s[j-1]
    return [F((n-j)*factorial(j)*s[j], n*perm(n,j)) for j in range(n)]
def z(d):
    a=1; n=len(d)
    for j,x in enumerate(d):
        a+=x-1
        if not a:return j+1
    return n
def weight(c):
    from math import comb
    d={(0,0):1};n=len(c)
    for v in c:
        e=Counter(d)
        for (k,s),a in d.items():e[k+1,s+v]+=a
        d=e
    return sum(F(d.get((i,1),0),i*comb(n,i)) for i in range(1,n+1))
cnt=Counter()
for n in range(1,7):
  perms=list(permutations(range(n)))
  for d in combinations_with_replacement(range(n+1),n):
    if sum(d)>n:continue
    cf=edge_counts(d); expz=F(sum(z([d[i] for i in pi]) for pi in perms),factorial(n))
    assert expz>=sum(cf)
    if n<=5:
     m=sum(d);owner=[i for i,h in enumerate(d) for _ in range(h)];vis=Counter()
     for pi in perms:
        adj=[[] for _ in d]
        for j in range(m):adj[owner[j]].append(pi[j])
        for root in range(n):
            seen={root};q=[(root,0)]
            for v,j in q:
                vis[j]+=1
                for u in adj[v]:
                    if u in seen:
                        assert u==root
                    else:seen.add(u);q.append((u,j+1))
            cnt['rooted-matchings']+=1
     assert [F(vis[j],n*factorial(n)) for j in range(n)]==cf
    cnt['queue-multisets']+=1
for n in range(1,7):
  for c in combinations_with_replacement((-4,-2,-1,0,1,2,3,6),n):
    if sum(c)<1 or max(c)<2:continue
    w=weight(c); charge=F(0)
    for i,a in enumerate(c):
        if a<2: continue
        l=c[:i]+c[i+1:];h=0
        for pi in permutations(l):
            s=0
            for j in range(n):
                if s>0:break
                h+=s>=2-a
                if j<n-1:s+=pi[j]
        charge+=F(h,factorial(n-1))
    assert n*(1-w)==charge
    cnt['integer-bands']+=1
print('PASS',dict(cnt))
