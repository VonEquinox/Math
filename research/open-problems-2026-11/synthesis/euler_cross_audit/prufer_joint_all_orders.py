"""Cross-check all joint-cut multiplicities for fixed degree labelled trees."""
from collections import Counter,defaultdict
from itertools import combinations,product
from math import factorial,prod
from heapq import heapify,heappop,heappush
def cuts(N,code,u):
    g=[set()for _ in range(N)]; d=[1+x for x in u]
    heap=[i for i,x in enumerate(d)if x==1];heapify(heap)
    for a in code:
        b=heappop(heap);g[a].add(b);g[b].add(a)
        d[a]-=1
        if d[a]==1:heappush(heap,a)
    a,b=heap;g[a].add(b);g[b].add(a)
    c=[]
    def go(u,v):
        mask=1<<u
        for z in g[u]:
            if z==v:continue
            w=go(z,u);mask|=w;c.append(w)
        return mask
    go(0,-1)
    return sorted(c)
def formula(N,bs,u):
    whole=(1<<N)-1
    if any(a&b and a&b!=a and a&b!=b for i,a in enumerate(bs)for b in bs[i+1:]):
        return 0
    U=(*bs,whole);children={a:[]for a in U}
    for a in bs:
        ps=[p for p in U if p!=a and a&p==a]
        children[min(ps,key=int.bit_count)].append(a)
    p=1
    for a,K in children.items():
        block=a^sum(K)
        assert block
        st=block.bit_count(); degree=len(K)+(a!=whole)
        assert sum(u[i] for i in range(N) if block>>i&1)==st+degree-2
        p*=factorial(st+degree-2)
    div=prod(factorial(x)for x in u)
    assert p%div==0
    return p//div
for N in range(2,7):
    hist=defaultdict(Counter); totals=Counter()
    for code in product(range(N),repeat=N-2):
        u=tuple(code.count(i) for i in range(N)); totals[u]+=1
        ci=cuts(N,code,u)
        hist[u].update(s for k in range(N) for s in combinations(ci,k))
    cnt=[0,0]
    for u,H in hist.items():
        hits=[m for m in range(2,1<<N,2) if sum(1-u[i]for i in range(N)if m>>i&1)==1]
        assert totals[u]==formula(N,(),u)
        for k in range(len(hits)+1):
            for s in combinations(hits,k):
                x=formula(N,s,u)
                assert H[s]==x,(N,u,s,H[s],x)
                cnt[0]+=1;cnt[1]+=bool(x)
    print('N',N,'degree profiles',len(hist),'families checked',cnt,flush=True)
