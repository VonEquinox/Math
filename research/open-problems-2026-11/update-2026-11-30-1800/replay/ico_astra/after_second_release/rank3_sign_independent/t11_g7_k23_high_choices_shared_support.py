#!/usr/bin/env python3
"""High true primitive cuts forced by exact low common-shape exposure, h6/g7 no repeat."""
import argparse,json
from collections import Counter
from functools import lru_cache
import numpy as np
from t11_g7_k23_common_shape_fast_exact import build,native_rows

def main():
    ap=argparse.ArgumentParser();ap.add_argument("raw");ap.add_argument("cases");ap.add_argument("role_words");ap.add_argument("verified_exposure_log");a=ap.parse_args()
    raw=json.load(open(a.raw));A=native_rows(raw)
    cases={x['m']:x for x in json.load(open(a.cases))}
    S=[{f for f in range(32) if A[j,f]} for j in range(30)]
    words={}
    for c in json.load(open(a.role_words)):
        m=c['m'];L=[i for i in range(30) if m>>i&1]
        words[m]={tuple(L[i] for i in q) for q,_ in c['live']}
    stats={m:Counter() for m in cases}
    for rec in map(json.loads,open(a.verified_exposure_log)):
        if "T" not in rec:continue
        m=rec['m'];c=cases[m];L=[i for i in range(30) if m>>i&1];T=tuple(rec['T'])
        stat=stats[m]
        stat["all"]+=1
        if T not in words[m]:
            stat["orientation"]+=1
            continue
        if rec["result"]!="open":
            stat["commonShape"]+=1
            continue
        _,U,_,_,_=build(A,L,T,rec["high"])
        P=[set() for _ in range(5)]
        for k in rec["allowed"]:
            i,f=U[k];P[i].add(f)
        R={}
        for i,j in enumerate(T):
            R[j]=set(range(32))-S[j]-P[i//3]-P[2+i%3]
        from itertools import combinations
        G=list(combinations(L,3))
        H=[]
        for j,data in c["dates"]:
            if j not in rec["high"]:
                continue
            v=[k for k in data if all(not (S[j]&R[e]) for e in G[k])]
            if v: H.append((j,v))
        if len(H)<5:
            stat["neededFacetSupport"]+=1
            continue
        match={}
        def realize(i,seen):
            for g in H[i][1]:
                if g in seen:continue
                seen.add(g)
                if g not in match or realize(match[g],seen):
                    match[g]=i;return True
            return False
        for i in range(len(H)):
            realize(i,set())
        if len(match)<5:
            stat["distinctPrimitive"]+=1
            continue
        stat["left"]+=1
        print(json.dumps({"m":m,"T":T,"needed":{j:sorted(v) for j,v in R.items()},"high":H,"matches":len(match)},separators=(",",":")),flush=True)
    print(json.dumps({"trace":stats,"sum":sum(stats.values(),Counter())},separators=(",",":")),flush=True)
if __name__=="__main__":
    main()
