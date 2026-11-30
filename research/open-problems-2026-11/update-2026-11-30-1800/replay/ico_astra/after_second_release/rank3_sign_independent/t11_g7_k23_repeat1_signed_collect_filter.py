#!/usr/bin/env python3
"""Filter a complete old literal support chart census by shared signed Gamma shapes."""
import argparse,json
from collections import Counter
from itertools import combinations
from functools import lru_cache
from t11_g7_k23_repeated_common_shape_fast_exact import native_rows

def main():
    pa=argparse.ArgumentParser();pa.add_argument("raw");pa.add_argument("groups");pa.add_argument("signs");pa.add_argument("older");a=pa.parse_args()
    A=native_rows(json.load(open(a.raw)));S=[sum(1<<f for f in range(32) if A[j,f]) for j in range(30)]
    D=json.load(open(a.signs));key=lambda x:(x.get("whole",x.get("m")),tuple(x["repeat"]))
    GR={key(x):x for x in json.load(open(a.groups))["GG"]}
    RR={key(x):x["ray"] for x in D["GS"]}
    WORD={(*key(x),tuple(x["T"])):x for x in D["roles"]}
    C=list(combinations(range(6),3));out=Counter()
    @lru_cache(maxsize=50000)
    def step(k,i,z):
        g=RR[k][i];p=n=0
        for w,a,b in g:
            if not (w&z):p|=a;n|=b
        return p,n
    for x in map(json.loads,open(a.older)):
        if x.get("status")!="open": continue
        k=key(x);u=WORD.get((*k,tuple(x["T"])))
        if not u:
            out["noRole"]+=1;continue
        R=[j for j in range(30) if k[0]>>j&1];d=[sum(1<<i for i,j in enumerate(R) if z>>j&1) for z in GR[k]["D"]];dp=sum(m<<(6*i) for i,m in enumerate(d));Q=[];marked=set(u["high"])
        st=Counter()
        for p in x["patterns"]:
            if any(j not in marked for j,h in p):
                st["notActualHigh"]+=1;continue
            hmask=0;zz=[0]*6
            for j,h in p:
                hmask|=1<<h
                for i in C[h]: zz[i]|=S[j]
            H=[step(k,i,z) for i,z in enumerate(zz)]
            forbidP=sum((d[i]&~p0)<<(6*i) for i,(p0,n0) in enumerate(H))
            forbidN=sum((d[i]&~n0)<<(6*i) for i,(p0,n0) in enumerate(H))
            if any((w&hmask)==hmask and not (sg&forbidP) and not ((dp^sg)&forbidN) for w,sg in u["pack"]):
                Q.append(p);st["ok"]+=1
            else: st["noCommonSignedShape"]+=1
        status="open" if Q else "closed"
        out[status]+=1;out.update(st)
        print(json.dumps({**{i:x[i] for i in ['m','repeat','T']},'status':status,'patterns':Q,'ct':st},separators=(',',':')),flush=True)
    print(json.dumps({'summary':out},separators=(',',':')))
if __name__=='__main__':
    main()
