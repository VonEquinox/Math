"""Two generic dense kernels sharing three mixed-sign raws; both other
actual classes are one native. Enter all exact atlas charts reaching 9 native
receivers with b+6 local positive forms; test 3 signed projective pair lines."""
from replay_common import *
import json
basis={}
AT=json.loads((FROZEN/'rank5_all_real_graph_zeros.json').read_text())
cert=Counter()
for E,Z,p in AT:
    w=p[0][-1]
    K=Counter(v for e in E for v in e)
    J=tuple(i for i,k in K.items()if k>=2)
    b=[mask(e)for e in E]
    for k in range(min(7,len(J))+1):
        n=max(sum((t&i)==t for t in b)for i in map(mask,combinations(J,k)))
        cert[w,k]=max(n,cert[w,k])
print('all real atlas receiver capacities to 7 shared',dict(sorted(cert.items())),flush=True)
for w in (20,22,26,28,30):
    assert max(v+7-k for (a,k),v in cert.items()if a==w)<=9
    for k in range(7):
        assert cert[w,k]+7-k<9
    if w>=26:assert cert[w,7]<9
def vid(E,Z):return tuple(sorted((mask(j for j,e in enumerate(E)if k in e),z)for k,z in enumerate(Z)))
expected={vid(E,Z):(p[0][-1],E,Z)for E,Z,p in AT if p[0][-1] in (20,22)}
found={}
for w,beta,U,E,Z in models((20,22)):
    key=vid(E,Z)
    assert expected[key][0]==w
    found.setdefault(key,[]).append((w,beta,U,E,Z))
assert set(expected)==set(found), (len(expected),len(found))
print('complete true paired-width explicit models',len(found),dict(Counter(w for k in found.values()for w,*_ in k)),flush=True)
def matchings(X):
    if not X:yield ()
    else:
        for b in X[1:]:
            for aft in matchings(tuple(i for i in X[1:]if i!=b)):yield ((X[0],b),*aft)
ct=Counter();sol=[]
for data in found.values():
    for w,beta,U,E,Z in data:
        S0=tuple(sorted(k for k,v in Counter(k for e in E for k in e).items()if v>=2))
        MM=ref([U[i]for i in S0])[0]
        X={i:tuple(U[i][b]for b in MM)for i in S0}
        @lru_cache(None)
        def relation(a):
            r=len(ref([X[i]for i in a])[0])
            return r,tuple(ker(list(zip(*(X[i]for i in a)))))
        ms=[mask(e)for e in E]
        for J in combinations(S0,7):
            v=mask(J);F=tuple(i for i,k in enumerate(ms)if k&v==k)
            if len(F)<8:continue
            ct[w,'saturation']+=1
            for b in J:
                T=tuple(i for i in J if i!=b)
                for p,q,r in matchings(T):
                    ct[w,'pair layouts']+=1
                    (a,c),(d,e),(f,g)=p,q,r
                    rr,ks=relation(tuple(sorted((a,c,d,e))))
                    if rr==4:continue
                    # All these point pairs are independent. Keep a formally
                    # deferred rank-two exception instead of claiming it away.
                    if rr<=2:
                        ct[w,'deferred coincident pair']+=1
                        sol.append((w,str(beta),J,F,b,p,q,r,'coincident'));continue
                    assert len(ks)==1
                    C=dict(zip(sorted((a,c,d,e)),ks[0]))
                    if sign(mul(C[a],C[c]))>=0 or sign(mul(C[d],C[e]))>=0:continue
                    ct[w,'one signed pair concurrence']+=1
                    D=add(scale(X[a],C[a]),scale(X[c],C[c]))
                    assert any(u!=O for u in D)
                    r0=len(ref([X[f],X[g],D])[0])
                    if r0==3:continue
                    assert r0==2
                    v0=ker(list(zip(X[f],X[g],D)))
                    assert len(v0)==1
                    if sign(mul(v0[0][0],v0[0][1]))>=0:continue
                    ct[w,'three signed pair lines']+=1
                    sol.append((w,str(beta),J,F,b,p,q,r,'exact'))
print('native projective line concurrence',dict(sorted(ct.items())),'remaining',len(sol),flush=True)
(R/'t10_generic_two_dense_triple_axis_mixed_ge8_survivors.json').write_text(json.dumps(sol,separators=(',',':'))+'\n')
