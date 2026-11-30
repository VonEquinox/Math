#!/usr/bin/env python3
"""Exact cross-column private capacity for one/two repeated H roots in h6/g7."""
import argparse,json
from itertools import combinations
from collections import Counter
from t11_g7_k23_repeated_common_shape_fast_exact import build,native_rows

def mul(a,b):
    c,d=a; e,f=b
    return c*e+d*f,c*f+d*e+d*f
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def sign(x):
    u,v=x;t=2*u+v
    if not t:return (v>0)-(v<0)
    if not v or t*v>0:return (t>0)-(t<0)
    return ((t>0)-(t<0))* (1 if t*t>5*v*v else -1)
def cpr(x,y):
    a,b=x;c,d=y
    return sign(sub(mul(a,d),mul(c,b)))

def process(raw,A,case,swap=False):
    m=case["m"];L=[j for j in range(30) if m>>j&1]; T=tuple(case["T"]);R=[tuple(j for j in L if u>>j&1) for u in case["repeat"]]
    _,V,_,_,_=build(A,L,T,case["high"],repeat=R)
    P=[{f for k,f in (V[p] for p in case["allowed"]) if k==i} for i in range(5)]
    S=raw['S'];F=[{f for f in range(32) if sign(tuple(S[f][j]))>0} for j in range(30)]
    loc={j:(i//3,2+i%3) for i,j in enumerate(T)}
    log=[];tight=[]
    for _ in range(162):
        if any(not p for p in P):
            return {"status":"emptyExterior","proof":log}
        changed=False
        for e,f in ([(f,e) for e,f in R[::-1]] if swap else R):
            i,j=loc[e]; k,l=loc[f]; C=F[e]-P[i]-P[j]; D=F[f]-P[k]-P[l]
            if (C-F[f]) or (D-F[e]):
                return {"status":"faceZero","pair":[e,f],"cells":[sorted(C-F[f]),sorted(D-F[e])],"proof":log}
            lows=[((tuple(S[r][f]),tuple(S[r][e])),r) for r in sorted(D)]
            highs=[((tuple(S[r][f]),tuple(S[r][e])),r) for r in sorted(C)]
            lo=next(iter(lows),None);hi=next(iter(highs),None)
            for c in lows:
                if cpr(c[0],lo[0])>0:lo=c
            for c in highs:
                if cpr(c[0],hi[0])<0:hi=c
            if lo is None or hi is None:continue
            q=cpr(lo[0],hi[0])
            if q>0:
                return {"status":"jointCapacity","pair":[e,f],"lower":lo,"upper":hi,"proof":log}
            if q<0:continue
            a=lo[0];tight.append([e,f,lo[1],hi[1]])
            for row,J,u,K in [(C,(k,l),f,D),(D,(i,j),e,C)]:
                for r in sorted(row):
                    x=(tuple(S[r][f]),tuple(S[r][e]))
                    if cpr(x,a)==0:
                        change=[i for i in J if r in P[i]]
                        if change:
                            log.append([e,f,r,u,change,lo[1],hi[1]])
                            for i in change:P[i].discard(r)
                            changed=True
        if not changed:
            return {"status":"open","remaining":[sorted(p) for p in P],"proof":log,"tight":list(dict.fromkeys(map(tuple,tight)))}
    raise RuntimeError("Monotone saturation loop overflow")

def main():
    p=argparse.ArgumentParser();p.add_argument("raw");p.add_argument("common");p.add_argument("support");p.add_argument("--reverse",action="store_true");a=p.parse_args()
    raw=json.load(open(a.raw));A=native_rows(raw)
    def key(x): return x['m'],tuple(x['repeat']),tuple(x['T'])
    C={key(x):x for x in map(json.loads,open(a.common)) if x.get('result')=='open'}
    T=[key(x) for x in map(json.loads,open(a.support)) if x.get('status')=='open']
    cnt=Counter()
    for k in T[::-1] if a.reverse else T:
        q=process(raw,A,C[k],a.reverse);cnt[q["status"]]+=1
        print(json.dumps({"m":k[0],"repeat":k[1],"T":k[2],**q},separators=(",",":")),flush=True)
    print(json.dumps({"summary":cnt},separators=(",",":")),flush=True)
if __name__=="__main__":
    main()
