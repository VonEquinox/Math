#!/usr/bin/env python3
"""Exact repeated-root five-high shape affine test; unused H labels retained as independent gamma shapes."""
import argparse,json
from collections import Counter
from itertools import combinations
from functools import lru_cache
import numpy as np
from t11_g7_k23_repeated_common_shape_fast_exact import build,native_rows
from t11_g7_k23_high_contact_private_rank import Basis,kernel,mul,sub_lin,z

def cat(raw,A,G,case):
    S=raw["S"];T=tuple(case["T"]);m=case["m"];L=[j for j in range(30) if m>>j&1];re=[tuple(j for j in L if t>>j&1) for t in case["repeat"]]
    Q=[sum(1<<f for f in range(32) if A[j,f]) for j in range(30)]
    _,U,B,O,F=build(A,L,T,case["high"],repeat=re);allowed=case["allowed"]
    K=kernel(B[:,allowed]);V=[U[i] for i in allowed]
    E=[tuple(i for i,e in enumerate(T) if q>>e&1) for q in G["low"]]
    OWNER=[next(j for j,a in enumerate(E) if i in a) for i in range(6)]
    W={e:[[sum(u[k] for k,(a,b) in enumerate(V) if b==f and a in {i//3,2+i%3}) for u in K] for f in range(32)] for i,e in enumerate(T)}
    P=[sum(1<<f for a,f in V if a==j) for j in range(5)]
    req=[(0xffffffff^Q[e])&~(P[i//3]|P[2+i%3]) for i,e in enumerate(T)]
    base=[[(sum(int(a)*b for a,b in zip(f[allowed],u)),0) for u in K] for f in F]
    return S,T,m,L,Q,V,K,E,OWNER,W,req,base,O

def projected(raw,A,G,case,marks,env,rev=False):
    S,T,m,L,Q,V,K,E,OWNER,W,req,base,O=env; hstar=[0]*6
    IX=list(combinations(range(6),3)); C=[(j,IX[k]) for j,k in marks]
    for j,t in C:
        for k in t:hstar[k]|=Q[j]
    masks=[]
    for k,s in enumerate(hstar):
        u=d=0
        for p,b in G["R"][k]:
            if not p&s:u|=p;d|=b
        if d!=G["D"][k]:return "gamma"
        masks.append(u)
    for i,k in enumerate(OWNER):
        if req[i]&~masks[k]:return "requiredGamma"
    n=len(K);off=n+6;hUnused={}
    for k in range(6):
        if E[k] or not hstar[k]:continue
        I=[f for f in range(32) if masks[k]>>f&1]
        eq=A[[j for j in range(30) if not G["D"][k]>>j&1]][:,I]
        B=kernel(eq)
        if not B:return "rawSpaceEmpty"
        hUnused[k]=(off,I,B);off+=len(B)
    def zero():return [z]*off
    def stress_rows(h,r):
        out=zero()
        for f in range(32):
            if A[r,f]:
                x=int(A[r,f])
                out=[(a+x*c,b+x*d) for (a,b),(c,d) in zip(out,h[f])]
        return out
    P=[]
    for i,e in enumerate(T):
        L0=[]
        for f in range(32):
            v=zero();v[:n]=[(-x,0) for x in W[e][f]];v[n+i]=tuple(S[f][e]);L0.append(v)
        P.append(L0)
    U={}
    for k,(p,I,B) in hUnused.items():
        U0=[zero() for f in range(32)]
        for i,f in enumerate(I):
            for r,b in enumerate(B):U0[f][p+r]=(b[i],0)
        U[k]=U0
    H={k:[P[i] for i in E[k]] if E[k] else [U[k]] for k in range(6) if E[k] or k in U}
    R=Basis()
    for k,hh in H.items():
        I=[f for f in range(32) if not masks[k]>>f&1]
        if rev:I.reverse()
        for h in hh:
            for f in I:R.add(h[f])
    for _ in range(off+1):
        change=False;Z0={}
        for k,hh in H.items():
            for f in range(32):
                if any(R.zero(h[f]) for h in hh):
                    for h in hh:
                        if R.add(h[f]):change=True
                    Z0[(k,f)]=True
        for j,I in C:
            own={f:[k for k in I if (k,f) not in Z0] for f in range(32) if not Q[j]>>f&1}
            if any(not k for k in own.values()):return "highFacet"
            if any(not any(k in z for z in own.values()) for k in I):return "unusedSelectedZero"
            for k in I:
                L0=[f for f,w in own.items() if w==[k]]
                for f in L0[1:]:
                    f0=L0[0]
                    for h in H[k]:
                        z0=sub_lin([mul(tuple(S[f0][j]),p) for p in h[f]],[mul(tuple(S[f][j]),p) for p in h[f0]])
                        if R.add(z0):change=True
        if not change:break
    else:raise RuntimeError("exact closure rank exceeded")
    for i in range(6):
        p=zero();p[n+i]=(1,0)
        if R.zero(p):return "zeroScale"
        k=OWNER[i]
        for f in range(32):
            if req[i]>>f&1 and R.zero(P[i][f]):return "forcedLowPrivate"
    for k,hh in H.items():
        for j in L:
            if G["D"][k]>>j&1 and any(R.zero(stress_rows(h,j)) for h in hh):return "forcedHighRawStress"
    need=set(j for j,k in C);can=0
    for a,q in zip(base,O):
        v=a+[z]*(off-len(a))
        if q[0]=="high":
            if R.zero(v):
                if q[2] in need:return "notGenuineHigh"
            else:can+=1
        elif R.zero(v):return "forcedLowExterior"
    return "ok" if can>=5 else "notEnoughHigh"

def main():
    p=argparse.ArgumentParser();p.add_argument("raw");p.add_argument("gamma");p.add_argument("common");p.add_argument("marks");p.add_argument("--reverse",action="store_true");p.add_argument("--shard",type=int,default=0);p.add_argument("--num-shards",type=int,default=1);a=p.parse_args()
    Raw=json.load(open(a.raw));A=native_rows(Raw);key=lambda x:(x["m"],tuple(x["repeat"]),tuple(x["T"]))
    G={(g["whole"],tuple(g["repeat"])):g for g in json.load(open(a.gamma))["GG"]}
    E={key(x):x for x in map(json.loads,open(a.common)) if x.get("result")=="open"}
    C=[x for x in map(json.loads,open(a.marks)) if x.get("status")=="open"]
    C.sort(key=lambda x:(len(x["patterns"]),key(x)),reverse=a.reverse)
    C=[c for i,c in enumerate(C) if i % a.num_shards==a.shard]
    st=Counter()
    for c in C:
        o=key(c);g=G[o[:2]];r=E[o];env=cat(Raw,A,g,r)
        W=[];cnt=Counter()
        for Q in c["patterns"][::-1] if a.reverse else c["patterns"]:
            v=projected(Raw,A,g,r,Q,env,a.reverse);cnt[v]+=1
            if v=="ok":W.append(Q)
        st["families"]+=1;st["certainlyClosed"]+=not W;st.update(cnt)
        print(json.dumps({"m":o[0],"repeat":o[1],"T":o[2],"remaining":W,"ct":cnt},separators=(",",":")),flush=True)
    print(json.dumps({"summary":st},separators=(",",":")),flush=True)
if __name__=="__main__":
    main()
