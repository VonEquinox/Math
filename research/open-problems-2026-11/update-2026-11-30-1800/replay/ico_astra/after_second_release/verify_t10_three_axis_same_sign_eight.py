"""Three same-signed common raws, 4+4 actual dense; two true rooted squares,
and corresponding positive projective pairs have a common signed difference."""
from replay_common import *
import json
p=(R/'t10_concurrent_large_m3_saturations.py').read_text()
exec(p[:p.index('p=(R/')])
@lru_cache(None)
def small(F4,F5):
    F=F4|F5
    L=[]
    for u in (F4,F5):
        D=Counter(q for e in bits(u)for q in bits(K[e]))
        if sorted(D.values())!=[1,1,2,2,2]:return ()
        E=mask(q for q,b in D.items()if b==1)
        L.append(E)
    if L[0]!=L[1]:return ()
    out=[]
    S=[i for i in range(30)if not F>>i&1]
    for p in S:
        if K[p]!=L[0]:continue
        for q,r in combinations((j for j in S if j!=p),2):
            if K[q]^K[r]!=L[0]:continue
            v=0
            for i in (*bits(F),p,q,r):v|=K[i]
            if v==63:out.append((p,q,r))
    return tuple(out)
p=R/'t10_w26_dense_eight_support.py'
s=p.read_text();g={**globals()}
exec(s[s.index('B32='):s.index('d={}')],g)
sgok=g['sgok']
def targets(block,E):
    return mask(j for j,e in enumerate(E)if e&block==e)
def geometry(b,E,pa,pb,F,scope):
    G=targets((1<<b)|mask(pa),E)&F
    H=targets((1<<b)|mask(pb),E)&F
    if G.bit_count()!=4 or H.bit_count()!=4 or G&H:return False
    if not small(G,H):return False
    return (scope,b,pa,pb,G,H)
exact={}
for w,beta,U,E,Z in models((20,22)):exact[str(beta)]=(tuple(mask(e)for e in E),Z)
D=Counter();L=[]
for w,beta,J,F,b,p,q,r,z in json.loads((R/'t10_generic_two_dense_triple_axis_mixed_ge8_survivors.json').read_text()):
    E,Z=exact[beta];F=mask(F)
    for k in product((0,1),repeat=3):
        U=tuple(x[i]for x,i in zip((p,q,r),k))
        V=tuple(x[1-i]for x,i in zip((p,q,r),k))
        D[w,'signed metric pair allocations']+=1
        g=geometry(b,E,U,V,F,(w,beta))
        if g:L.append(g);D[w,'live']+=1
print('W20/W22 all true signed paired squares',dict(D),'live',len(L),flush=True)
from t10_w26_physical_formula import AT
geom={}
for j,(E,Z)in enumerate(AT):geom.setdefault(tuple(map(tuple,E)),[]).append((j,Z))
for E0,J,F0 in json.loads((R/'t10_triple_axis_dense_w26_eight_survivors.json').read_text()):
    E=tuple(mask(e)for e in E0);F=mask(F0)
    for b in J:
        t=set(J)-{b}
        for U in combinations(sorted(t),3):
            V=tuple(sorted(t-set(U)))
            if U>V:continue
            d=geometry(b,E,U,V,F,26)
            if not d:continue
            D[26,'two true rooted squares with same labeled K6 end']+=1
            for nu,Z in geom[tuple(map(tuple,E0))]:
               for V0 in permutations(V):
                   P=tuple(zip(U,V0));D[26,'support signed pairing tries']+=1
                   if sgok(Z,P):L.append((nu,P,d));D[26,'live']+=1
print('all real graph branches for same signs',dict(D),'total',len(L),flush=True)
(R/'t10_three_axis_same_sign_eight_survivors.json').write_text(json.dumps(L,separators=(',',':'))+'\n')
