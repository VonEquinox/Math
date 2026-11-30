#!/usr/bin/env python3
"""Repeated high-root literal low-height-pins over Q(phi), no floating rejection."""
import argparse,json
import numpy as np
from collections import Counter
from t11_g7_k23_repeated_common_shape_fast_exact import build,native_rows
from t11_g7_k23_high_contact_private_rank import Basis,kernel,sub_lin,scale_lin,mul,z

def process(raw,A,data,rec,rev=False):
    m=rec["m"];T=tuple(rec["T"]);S=raw["S"];Q=[{f for f in range(32) if A[j,f]} for j in range(30)]
    L=[j for j in range(30) if m>>j&1];R=[tuple(j for j in L if u>>j&1) for u in rec["repeat"]]
    _,V,G,mark,F=build(A,L,T,rec["high"],repeat=R)
    ids=rec["allowed"];K=kernel(G[:,ids]);J=[V[i] for i in ids];E=Basis();ext=[]
    W={};H={};F0={};pending=[];Q0=(0,0)
    P=[{f for k,f in J if k==i} for i in range(5)]
    for k,e in enumerate(T):
        label={k//3,2+k%3}
        W[e]=[[sum(v[i] for i,(a,b) in enumerate(J) if a in label and b==f) for v in K] for f in range(32)]
    for e,f in R:
        for a,b in ((f,e),(e,f)) if rev else ((e,f),(f,e)):
            t0=min(Q[b]-Q[a]);F0[a]=t0;ext.append([(u,0) for u in W[a][t0]])
            d=tuple(S[t0][a]);assert d!=Q0
            h=[sub_lin(scale_lin(tuple(S[r][a]),W[a][t0]),scale_lin(d,W[a][r])) for r in range(32)]
            H[a]=h
            k=data["low"].index((1<<e)|(1<<f));possible=0
            for ms,_ in data["R"][k]:possible|=ms
            todo=[r for r in range(32) if not possible>>r&1]
            if rev:todo.reverse()
            for r in todo:E.add(h[r])
            i,j=T.index(a),T.index(b)
            req=((set(range(32))-Q[a]-P[i//3]-P[2+i%3])|
                 (set(range(32))-Q[b]-P[j//3]-P[2+j%3]))
            pending.extend(([a,r],h[r]) for r in sorted(req))
    for x,e in enumerate(ext):
        if E.zero(e):return {"status":"pinScaleZero","rank":len(E.rows),"scale":x}
    for why,x in pending:
        if E.zero(x):return {"status":"forcedPrivateZero","rank":len(E.rows),"cells":why}
    stage={}
    for why,f in zip(mark,F):
        v=[(sum(int(a)*b for a,b in zip(f[ids],u)),0) for u in K]
        if why[0]=="high":
            if not E.zero(v):stage[why[2]]=v
        elif E.zero(v):return {"status":"unbalancedForcedZero","rank":len(E.rows),"stress":why}
    if len(stage)<5:return {"status":"notEnoughHigh","rank":len(E.rows),"max":len(stage)}
    return {"status":"open","dim":len(K),"rank":len(E.rows),"highs":sorted(stage)}

def main():
    p=argparse.ArgumentParser();p.add_argument("raw");p.add_argument("geometry");p.add_argument("common");p.add_argument("support");p.add_argument("--reverse",action="store_true");a=p.parse_args()
    raw=json.load(open(a.raw));A=native_rows(raw)
    def key(x):return x["m"],tuple(x["repeat"]),tuple(x["T"])
    G={(x["whole"],tuple(x["repeat"])):x for x in json.load(open(a.geometry))["GG"]}
    C={key(x):x for x in map(json.loads,open(a.common)) if x.get("result")=="open"}
    W=[key(x) for x in map(json.loads,open(a.support)) if x.get("status")=="open"]
    st=Counter()
    for T in W[::-1] if a.reverse else W:
        x=process(raw,A,G[T[:2]],C[T],a.reverse);st[x["status"]]+=1
        print(json.dumps({"m":T[0],"repeat":T[1],"T":T[2],**x},separators=(",",":")),flush=True)
    print(json.dumps({"summary":st},separators=(",",":")),flush=True)
if __name__=="__main__":
    main()
