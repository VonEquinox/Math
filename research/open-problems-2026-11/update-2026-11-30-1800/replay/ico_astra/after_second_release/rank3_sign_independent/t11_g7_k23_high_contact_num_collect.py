#!/usr/bin/env python3
"""Exact Q(phi) multi-high contact roster search reusing low common exterior shapes."""
import argparse,json
from collections import Counter
from itertools import combinations
from functools import lru_cache
from t11_g7_k23_common_shape_fast_exact import build,native_rows
from t11_g7_k23_high_contact_private_rank import Basis,kernel,mul,sub_lin,scale_lin,z

def geometry(S,Q,j,raw,W):
    J=set(Q[j]);E=[];h={};first={};r0={}
    for e in raw:
        r=sorted(J-set(Q[e]));assert r
        f0=r[0];r0[e]=f0
        first[e]=[(u,0) for u in W[e][f0]]
        H=[sub_lin(scale_lin(tuple(S[f][e]),W[e][f0]),scale_lin(tuple(S[f0][e]),W[e][f])) for f in range(32)]
        E.extend(H[f] for f in r);h[e]=H
    return (j,tuple(raw),h,first,r0,E)

def check(S,Q,T,V,R,stage,bases,supports):
    B=Basis();ref={}
    for j,raw,h,first,r0,E in bases:
        for e in raw:
            if e in ref:
                u=ref[e]
                a=[mul(tuple(S[u][e]),v) for v in first[e]]
                b=scale_lin(tuple(S[r0[e]][e]),Wenv[e][u])
                B.add(sub_lin(a,b))
            else:
                ref[e]=r0[e]
        for v in E:B.add(v)
        for e in raw:
            for f in range(32):
                if not (supports[e]>>f&1):B.add(h[e][f])
    depth=len(B.rows)
    for _ in range(len(stage)+32):
        changed=False
        for j,raw,h,first,r0,E in bases:
            owner={f:[i for i in raw if not B.zero(h[i][f])] for f in range(32) if f not in Q[j]}
            if any(not w for w in owner.values()):return "highFacet"
            if any(not any(i in w for w in owner.values()) for i in raw):return "highRawZero"
            for i in raw:
                F=[f for f,w in owner.items() if w==[i]]
                for f in F[1:]:
                    c=F[0]
                    P=sub_lin([mul(tuple(S[c][j]),v) for v in h[i][f]],[mul(tuple(S[f][j]),v) for v in h[i][c]])
                    if B.add(P):changed=True
        if not changed:break
    else:raise RuntimeError("private loop")
    for j,rr,h,first,r0,E in bases:
        if B.zero(stage[j]):return "notRealHigh"
        if any(B.zero(v) for v in first.values()):return "zeroScale"
    if any(B.zero(v) for v in V):return "forcedStress"
    if sum(not B.zero(v) for v in stage.values())<5:return "smallRealHigh"
    return "ok"


@lru_cache(maxsize=80000)
def gmask(m,e,Z):
    u=d=0
    for fm,sm in rootdata[m][e]:
        if not fm&Z:u|=fm;d|=sm
    return u if d==m^(1<<e) else 0

def fast_gate(m,C,star,req,bases):
    Z={}
    for j,raw,*_ in bases:
        for e in raw:Z[e]=Z.get(e,0)|star[j]
    U={e:gmask(m,e,m0) for e,m0 in Z.items()}
    if any(not u or req[e]&~u for e,u in U.items()):return None
    for j,raw,*_ in bases:
        u=0
        for e in raw:u|=U[e]
        if u!=(0xffffffff^star[j]):return None
    return U

def find(raw,exposure,base,c,words,cap,rev=False,support=False,collect=False):
    global Wenv
    A=native_rows(raw);S=raw['S'];Q=[{f for f in range(32) if A[j,f]} for j in range(30)]
    T=tuple(c["T"]);m=c["m"]; L=[j for j in range(30) if m>>j&1]
    _,V,G,R,F=build(A,L,T,exposure["high"])
    U=exposure["allowed"]; K=kernel(G[:,U]);J=[V[k] for k in U];Wenv={}
    star=[sum(1<<f for f in q) for q in Q];P=[sum(1<<f for k,f in J if i==k) for i in range(5)]
    req={e:(0xffffffff^star[e])&~(P[i//3]|P[2+i%3]) for i,e in enumerate(T)}
    for i,j in enumerate(T):
        v={i//3,2+i%3}
        Wenv[j]=[[sum(row[t] for t,(a,g) in enumerate(J) if a in v and g==f) for row in K] for f in range(32)]
    X=[[(sum(int(a)*b for a,b in zip(f[U],u)),0) for u in K] for f in F]
    stage={r[2]:v for r,v in zip(R,X) if r[0]=="high"}
    RV=[a for r,a in zip(R,X) if r[0]!="high"]
    triples=list(combinations(L,3));B0=[(j,g) for j,F in c["fits"] for g in F]
    C=sorted(B0,key=lambda x:(len(dict(c["fits"])[x[0]]),x),reverse=rev)
    if c["nMatch"]<5:return {"status":"singletonExcluded","visited":0}
    W={k:set(i for i,w in enumerate(words) if w>>k&1) for k in range(20)}
    D=[geometry(S,Q,j,triples[k],Wenv) for j,k in C]
    seen=Counter();used=0;field=0;list5=[]
    class Stop(Exception):pass
    def go(pre,rest,w):
        nonlocal used,field
        if len(pre)==5:
            if collect:
                list5.append([C[i] for i in pre]);return None
            return pre
        n=5-len(pre)
        if len({C[i][0] for i in rest})<n or len({C[i][1] for i in rest})<n:return None
        for ii,i in enumerate(rest):
            j,k=C[i];wd=w&W[k]
            if not wd:
                seen["sign"]+=1;continue
            re=[p for p in rest[ii+1:] if C[p][0]!=j and C[p][1]!=k and wd&W[C[p][1]]]
            if len({C[i][0] for i in re})<n-1 or len({C[i][1] for i in re})<n-1:continue
            cur=pre+[i]
            if pre:
                used+=1
                if used>(cap if support else 350000):raise Stop
                parts=[D[i] for i in cur]
                su=fast_gate(m,C,star,req,parts)
                if su is None:reason="sharedGamma"
                elif support or len(cur)<5:reason="ok"
                else:
                    field+=1
                    if field>cap:raise Stop
                    reason=check(S,Q,T,RV,R,stage,parts,su)
                seen[reason]+=1
                if reason!="ok":continue
            y=go(cur,re,wd)
            if y is not None:return y
        return None
    try:
        x=go([],list(range(len(C))),set(range(len(words))))
    except Stop:
        return {"status":"budget","visited":used,"counts":seen,"field":field,"choices":len(C),"patterns":list5}
    return {"status":"open" if x is not None or list5 else "closed","visited":used,"counts":seen,"field":field,"choices":len(C),"patterns":list5,"five":[C[i] for i in x] if x is not None else None}

def main():
    p=argparse.ArgumentParser();p.add_argument("raw");p.add_argument("exposure");p.add_argument("candidates");p.add_argument("words");p.add_argument("roots");p.add_argument("--support-only",action="store_true");p.add_argument("--budget",type=int,default=5000);p.add_argument("--reverse",action="store_true");p.add_argument("--mask",type=int);p.add_argument("--collect",action="store_true");a=p.parse_args()
    raw=json.load(open(a.raw));ex={tuple(x["T"]):x for x in map(json.loads,open(a.exposure)) if "T" in x}
    global rootdata
    rootdata={u["m"]:{int(i):a for i,a in u["V"].items()} for u in json.load(open(a.roots))}
    WW={}
    for c in json.load(open(a.words)):
        m=c["m"];L=[i for i in range(30) if m>>i&1]
        for ix,n,W in c["live"]:WW[tuple(L[i] for i in ix)]=W
    counts=Counter()
    rec=[x for x in map(json.loads,open(a.candidates)) if "T" in x]
    for c in (rec[::-1] if a.reverse else rec):
        m=c["m"];T=tuple(c["T"])
        if a.mask is not None and a.mask!=m:continue
        v=find(raw,ex[T],None,c,WW[T],a.budget,rev=a.reverse,support=a.support_only,collect=a.collect)
        counts[v["status"]]+=1;counts["models"]+=v["visited"]
        print(json.dumps({"m":m,"T":T,**v},separators=(",",":")),flush=True)
    print(json.dumps({"trace":counts},separators=(",",":")),flush=True)
if __name__=="__main__":main()
