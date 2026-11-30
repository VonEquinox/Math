from pathlib import Path
from collections import Counter
from itertools import product,permutations
import json
P=Path(__file__).resolve().parent
Q=json.loads((P/'t10_concurrent_large_m3_exact_charts.json').read_text())
def bits(m):return [i for i in range(10)if m>>i&1]
def invperm(w):
    g=[None]*len(w)
    for i,j in enumerate(w):g[j]=i
    return g
def encode(c,n,p):
    z=tuple(((v&12)|((v&1)<<1)|((v&2)>>1))if p else v for v in n)
    bb=[bits(k)for k in c]
    sig0=tuple(tuple(sorted(Counter(tuple(sorted(z[j]for j in J if i!=j))for J in bb if i in J).items()))for i in range(10))
    G={}
    for i in range(10):G.setdefault((z[i],sig0[i]),[]).append(i)
    Q=[]
    for key in sorted(G):Q.append(list(permutations(G[key])))
    f=None
    for U in product(*Q):
        w=tuple(i for l in U for i in l);g=invperm(w)
        A=tuple(z[i]for i in w);C=tuple(sorted(sum(1<<g[i]for i in J)for J in bb))
        if f is None or (A,C)<f:f=(A,C)
    return f
X0=[]
for c,*J in Q:
    w=J[:4];L=J[4:]
    assert c==len(L)
    a=tuple(sum(1<<r for r in range(4)if w[r]>>i&1)for i in range(10))
    z=min(encode(L,a,p)for p in (False,True))
    X0.append((c,*z))
Y=[]
for n,a,c in sorted(set(X0)):
    H=[]
    for j in c:
        x=15
        for i in bits(j):x&=a[i]
        H.append(x)
    S=[sum(bool(z>>i&1)for z in H)for i in range(4)]
    assert all((z&3)==3 for z in H if z&8)
    Y.append((n,a,c,H,S))
print('exact real samples',len(Q),'coarse isomorphism charts',len(Y))
print('circuit counts',dict(sorted(Counter(n for n,*_ in Y).items())))
print('all-local shape budgets',dict(sorted(Counter((n,tuple(s),sum(bool(z)for z in H)+1)for n,a,c,H,s in Y).items())))
(P/'t10_concurrent_large_m3_canonical.json').write_text(json.dumps(Y,separators=(',',':'))+'\n')
