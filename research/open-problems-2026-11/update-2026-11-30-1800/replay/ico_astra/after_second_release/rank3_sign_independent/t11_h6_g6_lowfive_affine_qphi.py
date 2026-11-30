#!/usr/bin/env python3
"""Exact repeated-root five-high shape affine test; unused H labels retained as independent gamma shapes."""
import argparse,json
from collections import Counter
from itertools import combinations
from functools import lru_cache
import numpy as np
from t11_h6_g6_lowfive_common_shape_py import build,native_rows
from t11_g7_k23_high_contact_private_rank import Basis,kernel,mul,sub_lin,z

def cat(raw,A,G,case):
    S=raw["S"];T=tuple(case["T"]);m=case["m"];L=[j for j in range(30) if m>>j&1];re=[tuple(j for j in L if t>>j&1) for t in case["groups"] if t.bit_count()==2]
    Q=[sum(1<<f for f in range(32) if A[j,f]) for j in range(30)]
    _,U,B,O,F=build(A,L,T,case["high"],repeat=re);allowed=case["allowed"]
    K=kernel(B[:,allowed]);V=[U[i] for i in allowed]
    E=[tuple(i for i,e in enumerate(T) if q>>e&1) for q in G["low"]]
    OWNER=[next(j for j,a in enumerate(E) if i in a) for i in range(len(T))]
    W={e:[[sum(u[k] for k,(a,b) in enumerate(V) if b==f and a in {i//3,2+i%3}) for u in K] for f in range(32)] for i,e in enumerate(T)}
    P=[sum(1<<f for a,f in V if a==j) for j in range(5)]
    req=[(0xffffffff^Q[e])&~(P[i//3]|P[2+i%3]) for i,e in enumerate(T)]
    base=[[(sum(int(a)*b for a,b in zip(f[allowed],u)),0) for u in K] for f in F]
    return S,T,m,L,Q,V,K,E,OWNER,W,req,base,O

def projected(raw,A,G,case,marks,env,rev=False,with_live_high=False):
    S,T,m,L,Q,V,K,E,OWNER,W,req,base,O=env; hstar=[0]*6
    IX=list(combinations(range(6),3)); C=[(j,IX[k]) for j,k in marks]
    for j,t in C:
        for k in t:hstar[k]|=Q[j]
    masks=[]
    for k,s in enumerate(hstar):
        u=d=0
        for p,b,*_ in G["R"][k]:
            if not p&s:u|=p;d|=b
        if d!=G["D"][k]:return "gamma"
        masks.append(u)
    for i,k in enumerate(OWNER):
        if req[i]&~masks[k]:return "requiredGamma"
    n=len(K);off=n+len(T);hUnused={}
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
    for i in range(len(T)):
        p=zero();p[n+i]=(1,0)
        if R.zero(p):return "zeroScale"
        k=OWNER[i]
        for f in range(32):
            if req[i]>>f&1 and R.zero(P[i][f]):return "forcedLowPrivate"
    for k,hh in H.items():
        for j in L:
            if G["D"][k]>>j&1 and any(R.zero(stress_rows(h,j)) for h in hh):return "forcedHighRawStress"
    need=set(j for j,k in C);can=[]
    for a,q in zip(base,O):
        v=a+[z]*(off-len(a))
        if q[0]=="high":
            if R.zero(v):
                if q[2] in need:return "notGenuineHigh"
            else:can.append(q[2])
        elif R.zero(v):return "forcedLowExterior"
    return ("ok",can) if len(can)>=6 and with_live_high else ("ok" if len(can)>=6 else "notEnoughHigh")


def main():
    pa=argparse.ArgumentParser()
    for x in ("raw","gamma","exterior"):pa.add_argument(x)
    pa.add_argument('--mark');pa.add_argument('--reverse',action='store_true');pa.add_argument('--shard',type=int,default=0);pa.add_argument('--mod',type=int,default=1)
    a=pa.parse_args();P=json.load(open(a.raw));A=native_rows(P)
    X={(r["m"],tuple(r["groups"])):r for r in json.load(open(a.gamma))}
    E=[r for r in map(json.loads,open(a.exterior)) if r.get("result")=="open"]
    key=lambda x:(x["m"],tuple(x["T"]),tuple(x["groups"]))
    O={} if not a.mark else {key(r):r["found"] for r in map(json.loads,open(a.mark)) if r.get("status")=="open"}
    st=Counter(); E=E[::-1] if a.reverse else E
    for i,r in enumerate(E):
        if i%a.mod!=a.shard:continue
        g=X[r["m"],tuple(r["groups"])];v=cat(P,A,g,r)
        x=projected(P,A,g,r,[],v,a.reverse,True)
        q= x if isinstance(x,str) else x[0];H=[] if isinstance(x,str) else x[1]
        W=[];step=Counter()
        for Q in O.get(key(r),[]):
            k=projected(P,A,g,r,Q,v,a.reverse)
            step[k]+=1
            if k=="ok":W.append(Q)
        st[q]+=1;st.update(step if a.mark else {})
        print(json.dumps(dict(m=r["m"],T=r["T"],groups=r["groups"],status=q,high=H,step=step,remaining=W),separators=(',',':')),flush=True)
    print(json.dumps({"summary":st}))
if __name__=="__main__":main()
