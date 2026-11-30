#!/usr/bin/env python3
"""Exact necessary exterior shapes for the no-repeat h6/g7 native K(2,3) lane.
HiGHS is used only to discover support certificates, all rejections are exact.
"""
import argparse
from fractions import Fraction
from functools import reduce
from itertools import combinations, permutations
import json
from math import prod, lcm, isqrt
from collections import Counter

import numpy as np

P=(1000000007,1000000009,998244353,1004535809,985661441,1012924417)
if not prod(P)>2**(3*101//2+2):
    raise ValueError("Insufficient CRT determinant bound")
for p in P:
    assert all(p%i for i in (2,*range(3,isqrt(p)+1,2))),p

def native_rows(raw):
    A=np.zeros((30,32),dtype=np.int64)
    for f,C in enumerate(raw["facets"]):
        for j in C:
            A[j,f]=1 if len(C)==3 else -1
    assert np.all(np.count_nonzero(A,axis=1)==4)
    return A

def roles(L):
    for ij in combinations(L[1:],2):
        front=(L[0],*ij)
        for tail in permutations([x for x in L if x not in front]):
            yield (*front,*tail)

def build(A,L,T,high=None,repeat=()):
    groups=(T[:3],T[3:],*((T[j],T[3+j]) for j in range(3)))
    S=(A!=0)
    Z=np.array([np.any(S[list(m)],axis=0) for m in groups])
    outside=[i for i in range(30) if i not in L]
    U=[(i,j) for i in range(5) for j in range(32) if not Z[i,j]]
    n=len(U)
    G=np.zeros((4*len(outside),n),dtype=np.int64)
    for k in range(1,5):
        for u,(g,f) in enumerate(U):
            if g==0:
                G[(k-1)*len(outside):k*len(outside),u]=-A[outside,f]
            elif g==k:
                G[(k-1)*len(outside):k*len(outside),u]=A[outside,f]*(1 if k==1 else -1)
    R=[]
    pair={u:v for p in repeat for u,v in (tuple(p),tuple(p)[::-1])}
    GG=[]
    for i,key in enumerate(T):
        if key not in pair: continue
        other=pair[key]
        left=(i//3,2+i%3)
        GG.append([A[other,f] if k in left else 0 for k,f in U])
        for f in range(32):
            if S[other,f] and not S[key,f]:
                R.append(("protect",i,f))
    if GG:
        G=np.concatenate((G,np.array(GG,dtype=np.int64)),axis=0)
    for i in range(5):
        for t in L:
            if t not in groups[i]:
                R.append(("outside",i,t))
    for i,key in enumerate(T):
        for t in L:
            if t!=key and pair.get(key)!=t:
                R.append(("root",i,t))
    if high is None:
        high=outside
    for t in high:
        R.append(("high",0,t))
    XX=[]
    for kind,i,t in R:
        if kind in ("root","protect"):
            g=(i//3,2+i%3)
        else:
            g=(i,)
        XX.append([(int(f==t) if kind=='protect' else A[t,f]) if k in g else 0 for k,f in U])
    return groups,U,G,R,np.array(XX,dtype=np.int64)

def verify_dual(G,inactive,vec):
    """Check exact integer-scaled G^T y <= -1 on remaining coords, <=0 elsewhere."""
    den,kv=vec
    return type(den) is int and den>0 and all(
        sum(int(G[i,j])*int(v) for i,v in kv)<=(-den if j in inactive else 0)
        for j in range(G.shape[1])
    )

def expose(G):
    from scipy.optimize import linprog
    n=G.shape[1]
    u=set();Gf=G.astype(np.float64);yb=np.zeros(G.shape[0])
    options={"presolve":True}
    B0=np.ones((1,n),dtype=np.float64);B1=np.ones(1)
    for _ in range(n+1):
        R=set(range(n))-u
        if not R:
            return sorted(u),None
        obj=np.array([-int(j in R) for j in range(n)])
        g=linprog(obj,A_eq=Gf,b_eq=yb,A_ub=B0,b_ub=B1,method="highs",options=options)
        if not g.success:
            return list(range(n)),None
        pos={j for j in R if g.x[j]>1e-9}
        if pos:
            u|=pos
            continue
        vv=g.eqlin.marginals
        for d in (1,4,32,128,2048,65536,1000000):
            y=[Fraction(float(v)).limit_denominator(d) for v in vv]
            D=lcm(*(a.denominator for a in y))
            dat=[D,[(i,int(a*D)) for i,a in enumerate(y) if a]]
            if verify_dual(G,R,dat):
                return sorted(u),dat
        return list(range(n)),None
    raise RuntimeError("Nonmonotone active exposure")

def exact_forced(G,F):
    """All coefficient rows are orthogonal sums of at most 8 ±1 positions."""
    if not G.shape[1]:
        return np.ones(F.shape[0],dtype=bool)
    rank=0;aug=np.zeros(F.shape[0],dtype=np.int64)
    assert np.all(np.count_nonzero(np.concatenate((G,F)),axis=1)<=8)
    assert G.shape[0]+1<=101
    for p in P:
        A=G.copy()%p; C=F.copy()%p
        k=0
        for j in range(G.shape[1]):
            i=next((i for i in range(k,A.shape[0]) if A[i,j]),None)
            if i is None:
                continue
            A[[i,k]]=A[[k,i]]
            A[k]=A[k]*pow(int(A[k,j]),p-2,p)%p
            A[k+1:]=(A[k+1:]-A[k+1:,j,None]*A[k])%p
            C=(C-C[:,j,None]*A[k])%p
            k+=1
        rank=max(rank,k)
        aug=np.maximum(aug,k+np.any(C,axis=1))
    return aug==rank

def single(A,L,T,high=None,saved=None,repeat=()):
    groups,U,G,R,F=build(A,L,T,high,repeat=repeat)
    n=G.shape[1]
    if saved is None:
        allowed,certificate=expose(G)
    else:
        allowed,certificate=saved["allowed"],saved.get("dual")
    dis=set(range(n))-set(allowed)
    assert not dis or certificate is not None
    if dis:
        assert verify_dual(G,dis,certificate)
    flags=exact_forced(G[:,allowed],F[:,allowed])
    culprits=[r for i,r in enumerate(R) if flags[i] and r[0]!="high"]
    potential=[r[2] for i,r in enumerate(R) if r[0]=="high" and not flags[i]]
    alive={U[k][0] for k in allowed}
    if len(alive)<5:
        result="forcedZeroLabel"
    elif culprits:
        result="forcedStressZero"
    elif len(potential)<5:
        result="fewCandidateHigh"
    else:
        result="open"
    return {"T":list(T),"result":result,"allowed":allowed,"dual":certificate,"culprits":culprits,"high":potential}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("raw");ap.add_argument("cases");ap.add_argument("--mask",type=int)
    ap.add_argument("--replay");a=ap.parse_args()
    A=native_rows(json.load(open(a.raw)));f=json.load(open(a.cases))
    W={}
    if a.replay:
        for row in map(json.loads,open(a.replay)):
            if "T" in row:W[(tuple(row["T"]),tuple(row.get("repeat",[])))]=row
    for c in f:
        m=c["m"]
        if a.mask is not None and m!=a.mask:continue
        L=[i for i in range(30) if m>>i&1]
        H=[x[0] for x in c["dates"]]

        re=c.get("repeat",[])
        grp=[tuple(v for v in L if y>>v&1) for y in re]
        assert all(len(x)==2 for x in grp)
        stats=Counter()
        for T in roles(L):
            Q=T,tuple(re)
            if a.replay and Q not in W:continue
            good=True;mt=[]
            for j,k in grp:
                u,v=(T.index(a) for a in (j,k))
                if u//3==v//3 or u%3==v%3:
                    good=False;break
                if u//3==1:u,v=v,u
                mt.append((u%3,v%3))
            if not good or len(mt)==2 and mt[0]==mt[1][::-1]:
                stats["repeatLocation"]+=1
                continue
            q=single(A,L,T,H,W.get(Q),repeat=grp)
            if a.replay: assert q["result"]==W[Q]["result"]
            stats[q["result"]]+=1
            print(json.dumps({"m":m,"repeat":re,**q},separators=(",",":")),flush=True)
        print(json.dumps({"scope":"whole repeated physical grouping","m":m,"repeat":re,"stat":stats},separators=(",",":")),flush=True)
if __name__=="__main__":
    main()
