"""All exact isolated W26 signed pair configurations: intersect true raw
positive row domains across two physical outputs and check original A."""
from t10_w26_physical_formula import *
from itertools import combinations
import json
kp=R/'t10_concurrent_large_m3_saturations.py'
v=kp.read_text();exec(v[:v.index('p=(R/')])
full=(1<<32)-1;native=(1<<30)-1
AP=[mask(i for i,a in enumerate(x)if a>0)for x in A]
AN=[mask(i for i,a in enumerate(x)if a<0)for x in A]
@lru_cache(None)
def trim(R,M):
    y=None
    while y!=R:
        y=R
        for j in bits(native^M):
            if not R&AP[j]:R&=~AN[j]
            if not R&AN[j]:R&=~AP[j]
    if not R:return 0
    return R
def rnk(W):
    # All real A minors ≤2^30 < p; exact rank of restricted masks.
    p=2147483647;B={}
    for g in W:
        y=list(g)
        for i in range(len(y)):
            if y[i]:
                if i not in B:B[i]=y;break
                f=B[i];a,b=y[i],f[i]
                for j in range(i,len(y)):y[j]=(y[j]*b-f[j]*a)%p
    return len(B)
@lru_cache(None)
def valid(R,must,may,cover):
    # must is the exactly nonzero fraction checked; may is a loose allowed
    # superset (no strength from treating optional marks as positive).
    M=trim(R,may)
    if not M or cover&~M:return False
    ks=list(bits(M));H=[]
    for j in bits(native^may):H.append(tuple(A[j][k] for k in ks))
    n=rnk(H)
    return all(rnk(H+[tuple(A[j][k] for k in ks)])>n for j in bits(must))
def small(F4,F5):
    F=F4|F5;h=[]
    for q in (F4,F5):
        V=Counter(v for i in bits(q)for v in bits(K[i]))
        h.append(mask(j for j,r in V.items()if r==1))
    assert h[0]==h[1] and h[0].bit_count()==2
    S=[i for i in range(30)if not F>>i&1]
    for j in S:
        if K[j]!=h[0]:continue
        for k,l in combinations((i for i in S if i!=j),2):
            if K[k]^K[l]!=h[0]:continue
            y=0
            for i in (*bits(F),j,k,l):y|=K[i]
            if y==63:yield (1<<j)| (1<<k)|(1<<l)
def ck(P):
    return tuple(sorted(tuple(sorted(p))for p in P))
Y=json.loads((R/'t10_w26_same_sign_eight_metric_survivors.json').read_text())
assert all(t=='constant' for j,p,t in Y)
I={(j,ck(p))for j,p,t in Y}
X=json.loads((R/'t10_three_axis_same_sign_eight_survivors.json').read_text())
D=Counter();Out=set()
for j,P,g in X:
    if (j,ck(P))not in I:continue
    _,b,V,W,x,y=g
    assert x.bit_count()==y.bit_count()==4 and not x&y
    E,Z=AT[j]
    V=[full^Z[i]for i,l in P];W=[full^Z[l]for i,l in P]
    a=full
    for r in V:a&=r
    c=full
    for r in W:c&=r
    for s in small(x,y):
        D['all actual F partitions']+=1
        if not valid(a,y,y|s,0) or not valid(c,x,x|s,0):continue
        D['two true off-axis pair domains']+=1
        if not all(valid(v&w,s,s,(v&~a)|(w&~c))for v,w in zip(V,W)):continue
        D['three shared raw domains']+=1
        Out.add((j,tuple(map(tuple,P)),b,x,y,s))
print('same signs W26 original shared raw support checks',dict(D),'remaining',len(Out),flush=True)
(R/'t10_w26_same_sign_eight_raw_support_survivors.json').write_text(json.dumps(sorted(Out),separators=(',',':'))+'\n')
