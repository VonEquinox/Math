#!/usr/bin/env python3
"""Complete optional high-support search for the one-/two-repeated H-root h6/g7 cases."""
import argparse,json
from itertools import combinations
from functools import lru_cache
from collections import Counter
from t11_g7_k23_repeated_common_shape_fast_exact import build,native_rows

def test(A,data,rec,words,cap,rev=False):
    m=rec["m"];L=[i for i in range(30) if m>>i&1];T=tuple(rec["T"])
    H=data["eligible"];I=list(combinations(range(6),3))
    K=[[] for _ in range(20)]
    for w in words:
        for k in range(20):
            if w>>k&1:K[k].append(w)
    K=list(map(frozenset,K))
    S=[sum(1<<f for f in range(32) if A[j,f]) for j in range(30)]
    grp=[tuple(j for j in L if p>>j&1) for p in rec["repeat"]]
    _,V,_,_,_=build(A,L,T,rec["high"],repeat=grp)
    P=[sum(1<<f for k,f in (V[p] for p in rec["allowed"]) if i==k) for i in range(5)]
    R={e:(0xffffffff^S[e])&~(P[i//3]|P[2+i%3]) for i,e in enumerate(T)}
    req=[0]*6
    for e,j in enumerate(data["low"]):
        for k in L:
            if j>>k&1:req[e]|=R[k]
    @lru_cache(maxsize=6000)
    def gate(i,z):
        v=d=0
        for w,s in data["R"][i]:
            if not (w&z):
                v|=w;d|=s
        return v if d==data["D"][i] and not (req[i]&~v) else 0
    C=[(j,k) for j,W in H if j in rec["high"] for k in W]
    cnt=Counter(j for j,k in C)
    C.sort(key=lambda a:(cnt[a[0]],a),reverse=rev)
    N=len(C);found=Counter();seen=0;marks=[]
    class Stop(Exception):pass
    class Many(Exception):pass
    init=[gate(i,0) for i in range(6)]
    if not all(init):return {"status":"initial","tested":0,"options":N}
    def go(pre,rest,W,Z,V):
        nonlocal seen
        if len(pre)==GOAL:
            if COLLECT:
                marks.append([C[i] for i in pre]);
                if len(marks)>MAXMARK:raise Many
                return None
            return pre
        n=GOAL-len(pre)
        if len({C[i][0] for i in rest})<n or len({C[i][1] for i in rest})<n:return None
        for t,i in enumerate(rest):
            j,k=C[i];T=I[k];F=K[k]&W
            if not F:continue
            rr=[u for u in rest[t+1:] if C[u][0]!=j and C[u][1]!=k and F&K[C[u][1]]]
            if len({C[u][0] for u in rr})<n-1 or len({C[u][1] for u in rr})<n-1:continue
            seen+=1
            if seen>cap:raise Stop
            L=Z.copy();U=V.copy()
            for r in T:L[r]|=S[j];U[r]=gate(r,L[r])
            if not all(U):
                found["star"]+=1;continue
            q=pre+[i]
            if any((U[I[C[t][1]][0]]|U[I[C[t][1]][1]]|U[I[C[t][1]][2]])!=(0xffffffff^S[C[t][0]]) for t in q):
                found["row"]+=1;continue
            x=go(q,rr,F,L,U)
            if x is not None:return x
        return None
    try:z=go([],list(range(N)),frozenset(words),[0]*6,init)
    except Stop:return {"status":"budget","tested":seen,"options":N,"counts":found,"patterns":marks}
    except Many:return {"status":"maxPattern","tested":seen,"options":N,"counts":found,"patterns":marks}
    return {"status":"open" if z is not None or marks else "closed","tested":seen,"options":N,"counts":found,"witness":[C[i] for i in z] if z is not None else None,"patterns":marks}

def main():
    p=argparse.ArgumentParser();p.add_argument("raw");p.add_argument("geometry");p.add_argument("common");p.add_argument("words");p.add_argument("--goal",type=int,default=5);p.add_argument("--repeat",type=int);p.add_argument("--collect",action="store_true");p.add_argument("--max-patterns",type=int,default=1000);p.add_argument("--budget",type=int,default=200000);p.add_argument("--reverse",action="store_true");a=p.parse_args()
    global GOAL,COLLECT,MAXMARK
    GOAL=a.goal;COLLECT=a.collect;MAXMARK=a.max_patterns
    A=native_rows(json.load(open(a.raw)));D=json.load(open(a.geometry));W=D["words"]
    G={(x["whole"],tuple(x["repeat"])):x for x in D["GG"]}
    word={(x["m"],tuple(x["repeat"]),tuple(x["T"])):x for x in json.load(open(a.words)) if x["W"]}
    rows=[x for x in map(json.loads,open(a.common)) if x.get("result")=="open" and (x["m"],tuple(x["repeat"]),tuple(x["T"])) in word]
    stat=Counter()
    for r in rows[::-1] if a.reverse else rows:
        if a.repeat is not None and len(r["repeat"])!=a.repeat:continue
        t=r["m"],tuple(r["repeat"])
        x0=word[(*t,tuple(r["T"]))];r["high"]=x0["high"]
        x=test(A,G[t],r,x0["W"],a.budget,a.reverse)
        stat[x["status"]]+=1;stat["tested"]+=x["tested"]
        print(json.dumps({**dict((i,r[i]) for i in ["m","repeat","T"]),**x},separators=(",",":")),flush=True)
    print(json.dumps({"rollup":stat},separators=(",",":")),flush=True)
if __name__=="__main__":main()
