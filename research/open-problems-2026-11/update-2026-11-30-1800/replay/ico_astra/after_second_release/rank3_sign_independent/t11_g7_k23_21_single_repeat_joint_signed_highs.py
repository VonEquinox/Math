#!/usr/bin/env python3
"""Literal single-repeat high contact assignment with one shared angular/required sign template."""
import argparse,json
from collections import Counter
from itertools import combinations
from functools import lru_cache
from t11_g7_k23_repeated_common_shape_fast_exact import build,native_rows

def attempt(A,data,opt,rec,argv):
    m=rec["m"]; T=tuple(rec["T"]);L=[j for j in range(30) if m>>j&1];R=[tuple(j for j in L if w>>j&1) for w in rec["repeat"]]
    _,var,_,_,_=build(A,L,T,rec["high"],repeat=R)
    ext=[sum(1<<f for g,f in (var[j] for j in rec["allowed"]) if g==i) for i in range(5)]
    Z=[sum(1<<f for f in range(32) if A[j,f]) for j in range(30)]
    req=[0]*6
    for i,e in enumerate(T):
        k=next(k for k in range(6) if data["low"][k]>>e&1)
        req[k]|=((0xffffffff^Z[e])&~(ext[i//3]|ext[2+i%3]))
    Y=opt["ray"]
    d=[sum(1<<i for i,j in enumerate(L) if u>>j&1) for u in data["D"]]
    D=sum(q<<(6*k) for k,q in enumerate(d))
    @lru_cache(maxsize=10000)
    def shape(k,s):
        w=p=n=0
        for mask,a,b in Y[k]:
            if not mask&s:w|=mask;p|=a;n|=b
        if (req[k]&~w) or (p|n)!=d[k]:return None
        return w, (d[k]&~p)<<(6*k), (d[k]&~n)<<(6*k)
    M=[shape(k,0) for k in range(6)]
    if any(v is None for v in M):return {"status":"initial","tests":0,"patterns":[]}
    C=[(j,k) for j,T0 in data["eligible"] if j in rec["high"] for k in T0]
    N=Counter(j for j,k in C)
    C.sort(key=lambda x:(N[x[0]],x),reverse=argv.reverse)
    W=opt["pack"];words=[tuple(x) for x in W];I=list(combinations(range(6),3))
    start=set(range(len(words)));tabs=[{i for i,(w,p) in enumerate(words) if w>>j&1} for j in range(20)]
    traces=Counter();tests=0;out=[]
    class Stop(Exception):pass
    class Many(Exception):pass
    def go(pre,rest,U,O,V):
        nonlocal tests
        n=argv.goal-len(pre)
        if n==0:
            out.append([C[i] for i in pre])
            if len(out)>argv.max_patterns:raise Many
            return not argv.collect
        if len({C[i][0] for i in rest})<n or len({C[i][1] for i in rest})<n:return False
        for t,i in enumerate(rest):
            j,k=C[i];w=U&tabs[k]
            if not w:continue
            r=[u for u in rest[t+1:] if C[u][0]!=j and C[u][1]!=k and w&tabs[C[u][1]]]
            if len({C[i][0] for i in r})<n-1 or len({C[i][1] for i in r})<n-1:continue
            tests+=1
            if tests>argv.budget:raise Stop
            X=O.copy();Q=V.copy()
            for b in I[k]:X[b]|=Z[j];Q[b]=shape(b,X[b])
            if any(v is None for v in Q):traces["star"]+=1;continue
            A0=sum(v[1] for v in Q);B0=sum(v[2] for v in Q)
            w={i for i in w if not words[i][1]&A0 and not (D^words[i][1])&B0}
            if not w:traces["signed"]+=1;continue
            v=pre+[i]
            if any((Q[I[C[t][1]][0]][0]|Q[I[C[t][1]][1]][0]|Q[I[C[t][1]][2]][0])!=(0xffffffff^Z[C[t][0]]) for t in v):
                traces["cover"]+=1;continue
            if go(v,r,w,X,Q):return True
        return False
    try: go([],list(range(len(C))),start,[0]*6,M)
    except Stop:return {"status":"budget","tests":tests,"patterns":out,"ct":traces}
    except Many:return {"status":"many","tests":tests,"patterns":out,"ct":traces}
    return {"status":"open" if out else "closed","tests":tests,"patterns":out,"ct":traces,"nOptions":len(words)}

def main():
    p=argparse.ArgumentParser();p.add_argument("raw");p.add_argument("gamma");p.add_argument("common");p.add_argument("signs");p.add_argument("--goal",type=int,default=5);p.add_argument("--budget",type=int,default=500000);p.add_argument("--max-patterns",type=int,default=1500);p.add_argument("--collect",action="store_true");p.add_argument("--reverse",action="store_true");a=p.parse_args()
    A=native_rows(json.load(open(a.raw)))
    D=json.load(open(a.signs))
    key=lambda x:(x.get("whole",x.get("m")),tuple(x["repeat"]))
    R={key(x):x for x in D["GS"]}
    G={key(x):x for x in json.load(open(a.gamma))["GG"]}
    C={(*key(x),tuple(x["T"])):x for x in map(json.loads,open(a.common)) if x.get("result")=="open"}
    st=Counter();W=D["roles"]
    for o in W[::-1] if a.reverse else W:
        q=key(o);r=C[(*q,tuple(o["T"]))];r["high"]=o["high"]
        x=attempt(A,G[q],dict(R[q],pack=o["pack"]),r,a)
        st[x["status"]]+=1;st["tests"]+=x["tests"]
        print(json.dumps({"m":q[0],"repeat":q[1],"T":o["T"],**x},separators=(",",":")),flush=True)
    print(json.dumps({"rollup":st},separators=(",",":")),flush=True)
if __name__=="__main__":
    main()
