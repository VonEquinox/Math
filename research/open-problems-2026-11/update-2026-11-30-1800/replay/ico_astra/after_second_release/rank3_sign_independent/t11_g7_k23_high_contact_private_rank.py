#!/usr/bin/env python3
"""Exact Q(phi) high-contact/low-shape rank test, with private-cell ratios."""
import argparse,json
from itertools import combinations
from collections import Counter
from functools import reduce
from math import gcd
import numpy as np
from sympy import Matrix
from sympy.polys.matrices import DomainMatrix
from t11_g7_k23_common_shape_fast_exact import build,native_rows,P

z=(0,0)
def mul(x,y):
    a,b=x; c,d=y
    return a*c+b*d,a*d+b*c+b*d
def sub(x,y):return x[0]-y[0],x[1]-y[1]
def scale_lin(a,b):return [(a[0]*x,a[1]*x) for x in b]
def sub_lin(a,b):return [sub(x,y) for x,y in zip(a,b)]
def simple(v):
    g=reduce(gcd,(z for a in v for z in a),0)
    return [(a//g,b//g) for a,b in v] if g>1 else v

class Basis:
    def __init__(self):self.rows=[]
    def reduce(self,r):
        for i,v in self.rows:
            a=r[i]
            if a==z:continue
            b=v[i]
            r=simple([sub(mul(b,x),mul(a,y)) for x,y in zip(r,v)])
        return r
    def add(self,r):
        u=self.reduce(r)
        ii=next((i for i,x in enumerate(u) if x!=z),None)
        if ii is None:return False
        self.rows.append((ii,u));return True
    def zero(self,r):
        return all(x==z for x in self.reduce(r))

def mr(A,p):
    T=A.copy()%p
    k=0
    for j in range(T.shape[1]):
        ii=np.flatnonzero(T[k:,j])
        if not len(ii):continue
        i=k+int(ii[0]);T[[i,k]]=T[[k,i]]
        T[k]=T[k]*pow(int(T[k,j]),p-2,p)%p
        T[k+1:]=(T[k+1:]-T[k+1:,j,None]*T[k])%p
        k+=1
        if k==T.shape[0]:break
    return k

def kernel(G):
    zz=DomainMatrix.from_Matrix(Matrix(G.tolist())).nullspace().to_Matrix()
    K=[[int(j) for j in a] for a in zz.tolist()]
    assert all(sum(int(u)*v for u,v in zip(r,a))==0 for r in G for a in K)
    assert max(mr(G,p) for p in P)+len(K)==G.shape[1]
    if K:
        probe=np.array([[u%P[0] for u in v] for v in K],dtype=np.int64)
        assert mr(probe,P[0])==len(K)
    return K

def singleton(S,Q,G,all_parts,stage,j,others,W,V):
    J=set(Q[j]);E=Basis();h={};first=[]
    for e in all_parts:
        row=sorted(J-set(Q[e]))
        assert row
        f0=row[0];first.append([(x,0) for x in W[e][f0]])
        H=[sub_lin(scale_lin(tuple(S[f][e]),W[e][f0]),scale_lin(tuple(S[f0][e]),W[e][f])) for f in range(32)]
        h[e]=H
        for f in row:
            E.add(H[f])
    changed=True
    for _ in range(32):
        if not changed:break
        changed=False
        owner={f:[i for i in all_parts if not E.zero(h[i][f])] for f in range(32) if f not in J}
        miss=[f for f,q in owner.items() if not q]
        if miss:return "facet",miss
        if any(not any(i in w for w in owner.values()) for i in all_parts):return "rawZero",[]
        for i in all_parts:
            F=[f for f,w in owner.items() if w==[i]]
            if len(F)>=2:
                anchor=F[0]
                for f in F[1:]:
                    P=sub_lin(
                      [mul(tuple(S[anchor][j]),x) for x in h[i][f]],
                      [mul(tuple(S[f][j]),x) for x in h[i][anchor]])
                    if E.add(P):changed=True
    else:raise RuntimeError("unbounded rank update")
    for r,f in zip(others,V):
        if E.zero(f):return "strict",list(r)
    if E.zero(stage[j]):return "notHigh",[j]
    if any(E.zero(v) for v in first):return "zeroScale",[]
    possible=sorted(k for k,v in stage.items() if not E.zero(v))
    if len(possible)<5:return "notEnoughOther",[len(possible)]
    return "ok",possible

def run(raw,exposure,c,rec,A):
    T=tuple(rec["T"]); m=rec["m"];L=[j for j in range(30) if m>>j&1];S=raw['S']
    Q=[{f for f in range(32) if A[j,f]} for j in range(30)]
    _,vars,G,R,F=build(A,L,T,exposure["high"])
    U=exposure["allowed"]; K=kernel(G[:,U])
    assert K
    J=[vars[k] for k in U]
    W={}
    for i,j in enumerate(T):
        labels={i//3,2+i%3}
        W[j]=[[sum(row[t] for t,(a,g) in enumerate(J) if a in labels and g==f) for row in K] for f in range(32)]
    X=[[(sum(int(a)*b for a,b in zip(f[U],u)),0) for u in K] for f in F]
    stage={r[2]:u for r,u in zip(R,X) if r[0]=="high"}
    ids=[r for r in R if r[0]!="high"];vals=[u for r,u in zip(R,X) if r[0]!="high"]
    B=list(combinations(L,3));H=[];counter=Counter();examples={}
    for j,choices in rec["high"]:
        v=[]
        for i in choices:
            k,c0=singleton(S,Q,G,B[i],stage,j,ids,W,vals)
            counter[k]+=1
            if k=="ok":v.append(i)
            elif k not in examples:examples[k]=[j,i,c0]
        if v:H.append((j,v))
    match={}
    def choose(i,seen):
        for k in H[i][1]:
            if k in seen:continue
            seen.add(k)
            if k not in match or choose(match[k],seen):match[k]=i;return True
        return False
    for i in range(len(H)):
        choose(i,set())
    return {"m":m,"T":T,"dim":len(K),"count":counter,"fits":H,"nMatch":len(match),"reason":examples}

def main():
    p=argparse.ArgumentParser();p.add_argument("raw");p.add_argument("exposure");p.add_argument("candidates");p.add_argument("selection",nargs="?",type=int);a=p.parse_args()
    raw=json.load(open(a.raw));A=native_rows(raw)
    exposure={tuple(x["T"]):x for x in map(json.loads,open(a.exposure)) if "T" in x}
    out=Counter()
    for rec in map(json.loads,open(a.candidates)):
        if "T" not in rec:continue
        if a.selection is not None and rec["m"]!=a.selection:continue
        r=run(raw,exposure[tuple(rec["T"])],None,rec,A)
        out["profiles"]+=1;out["left"]+=r["nMatch"]>=5
        out.update(r["count"])
        print(json.dumps(r,separators=(",",":")),flush=True)
    print(json.dumps(dict(out),separators=(",",":")),flush=True)
if __name__=="__main__":main()
