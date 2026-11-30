"""Literal common-row translation boxes from unique paired projective scales."""
from t10_w26_physical_formula import *
import json
I0=json.loads((R/'t10_w26_same_sign_eight_raw_support_survivors.json').read_text())
F={};ct=Counter();Rs=defaultdict(list)
for j,P,b,x,y,s in I0:
    E,Z=AT[j]
    if j not in F:
        C,U=affine(E,Z);assert len(C)==1
        Q={i:tuple(dot(q,C[0])for q in v)for i,v in U.items()}
        sg=next(sign(x)for q in Q.values()for x in q if x!=O)
        if sg<0:Q={i:tuple(neg(x)for x in q)for i,q in Q.items()}
        for i,q in Q.items():
            assert all(sign(t)>=0 for t in q) and mask(k for k,t in enumerate(q)if t==O)==Z[i]
        F[j]=Q
    Q=F[j]
    W=[Q[i]for z in P for i in z]
    H=[W[i]+W[i]for i in (0,1)]
    H.extend(tuple(neg(x)for x in W[i])+(O,)*32 for i in (2,3))
    H.extend((O,)*32+tuple(neg(x)for x in W[i])for i in (4,5))
    K0=ker(list(zip(*H)))
    assert K0
    if len(K0)!=1:
        ct['deferred multi-line dimension']+=1
        Rs['deferred'].append((j,P,b,x,y,s))
        continue
    k=K0[0]
    f=sign(k[0])
    if f==0 or not all(sign(a)==f and sign(b)==-f for a,b in zip(k[::2],k[1::2])):continue
    k=k if f>0 else tuple(neg(x)for x in k)
    pa=[scale(W[i],k[i])for i in (0,2,4)]
    pb=[scale(W[i],neg(k[i]))for i in (1,3,5)]
    D=diff(pa[0],pb[0]);assert all(diff(u,v)==D for u,v in zip(pa,pb))
    lo=[d if sign(d)>0 else O for d in D]
    hi=[]
    for a,b,c in zip(*pa):
        q=a
        for w in (b,c):
            if sign(sub(w,q))<0:q=w
        hi.append(q)
    if any(sign(sub(a,b))<0 for a,b in zip(hi,lo)):continue
    ct['chosen scalar and exact nonnegative box']+=1
    idx=[i for i,(a,b)in enumerate(zip(hi,lo))if a!=b]
    Eqs=[]
    P0=[sumq(v if a==1 else neg(v) for v,a in zip(lo,row)if a)for row in A]
    use=lambda j:[I if A[j][k]==1 else neg(I)if A[j][k]==-1 else O for k in idx]
    C=tuple(j for j in range(30)if not s>>j&1)
    for j in C:Eqs.append((*use(j),neg(P0[j])))
    n=len(idx)
    a,_=ref(Eqs)
    if n in a:continue
    ct['fixed lower/upper row equalities compatible']+=1
    bad=False
    for j in bits(s):
        p=(*use(j),neg(P0[j]))
        if len(ref(Eqs+[p])[0])==len(a):
            bad=True;break
    if not bad:
        ct['genuinely nonzero small rows not forced fixed']+=1
        Rs['remaining'].append((j,P,b,x,y,s,idx))
print('true W26 literal calibrated-shift box',dict(ct),{k:len(v)for k,v in Rs.items()},flush=True)
(R/'t10_w26_same_sign_eight_exact_box_survivors.json').write_text(json.dumps(Rs,separators=(',',':'))+'\n')
