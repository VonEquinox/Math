#!/usr/bin/env python3
"""Directed native 5-edge coflow classification for genuine h=6 / g=6 / q_out=5.

Primary exact scan of all 30C5 sets; separate graph-shape constructor.
Then H3 orbit quotient by slack-preserving physical permutations.
"""
import argparse
from collections import Counter
from itertools import combinations, product
import json

pa=argparse.ArgumentParser()
pa.add_argument("raw")
pa.add_argument("edges")
pa.add_argument("--reverse",action="store_true")
pa.add_argument("--data",action="store_true")
pa.add_argument("--perms",action="store_true")
a=pa.parse_args()
P=json.load(open(a.raw));E=[tuple(e) for e in json.load(open(a.edges))["edge"]]
assert sorted(E)==[(i,j) for i in range(6) for j in range(6) if i!=j]
I=range(30); Z=range(6); of={e:i for i,e in enumerate(E)}
def rankF(q):
    parent=list(Z)
    def it(x):
        while parent[x]!=x:x=parent[x]
        return x
    c=0
    for i in q:
        a,b=map(it,E[i])
        if a!=b:parent[a]=b;c+=1
    return c
def maximal_path_ok(q):
    # Every zero-sum pair of edge coordinates outside bridges has
    # proportional cycle evaluations exactly when their joint delete
    # removes less than two dimensions of the circulation space.
    R=rankF(q)
    if R>3 or any(rankF(q[:i]+q[i+1:])!=R for i in range(5)):return False
    for i,j,k in combinations(q,3):
        if all(rankF(tuple(t for t in q if t not in (u,v)))<R for u,v in ((i,j),(j,k),(i,k))):
            return False
    return True
T0=list(combinations(list(I)[::-1] if a.reverse else I,5))
allc={tuple(sorted(q)) for q in T0 if maximal_path_ok(q)}
def make(shape):
    L=set()
    if shape=="diamond":
        for B in combinations(Z,4):
            F=list(combinations(B,2))
            for i in range(6):
                for sign in product((1,-1),repeat=5):
                    e=[uv if s>0 else uv[::-1] for uv,s in zip(F[:i]+F[i+1:],sign)]
                    L.add(tuple(sorted(of[u] for u in e)))
    else:
        for B in combinations(Z,3):
            F=list(combinations(B,2))
            for i in range(3):
                for s in (1,-1):
                    e=[F[i] if s>0 else F[i][::-1]]
                    e+=list(F[:i]+F[i+1:])+[uv[::-1] for uv in F[:i]+F[i+1:]]
                    L.add(tuple(sorted(of[u] for u in e)))
    return L
D,M=make("diamond"),make("double")
assert len(D)==2880 and len(M)==120 and not(D & M)
assert allc==D|M
out={"scope":"genuine h=6, g=6, exactly five distinct outside failed native targets; only necessary coflow support","tested":len(T0),"diamond":len(D),"double_triangle":len(M)}
if a.data:
    from itertools import permutations
    F=P["facets"];S=P["S"];V=P["vertices"]
    def add(x,y):return x[0]+y[0],x[1]+y[1]
    def mul(x,y):
        a,b=x;c,d=y
        return a*c+b*d,a*d+b*c+b*d
    def dot(x,y):
        t=(0,0)
        for a,b in zip(x,y):t=add(t,mul(a,b))
        return t
    U=[[dot(v,w) for w in V] for v in V]
    tup=lambda v,u:tuple(U[j][u] for j in v)
    B=next(v for v in combinations(I,3) if len({tup(v,u) for u in I})==30 and any(
          sum((1 if sum(i>j for k,i in enumerate(t) for j in t[k+1:])%2==0 else -1)*prod for t,prod in
              [(t,mul(mul(U[v[0]][v[t[0]]],U[v[1]][v[t[1]]]),U[v[2]][v[t[2]]])[d]) for t in permutations(range(3))])
             for d in (0,1)))
    sig=[tup(B,u) for u in I]; BB=[tup(B,b) for b in B]
    inv={tuple(sorted(f)):i for i,f in enumerate(F)}
    G=[]
    for v in permutations(I,3):
        if [tup(v,b) for b in v]!=BB:continue
        U0={tup(v,u):u for u in I}
        if not all(t in U0 for t in sig):continue
        p=[U0[t] for t in sig]
        try:k=[inv[tuple(sorted(p[j] for j in f))] for f in F]
        except KeyError:continue
        if all(S[k[f]][p[j]]==S[f][j] for f in range(32) for j in I):G.append(p)
    assert len(G)==120 and len({tuple(p) for p in G})==120
    def rep(X):
        return sorted(x for x in X if all(tuple(sorted(p[i] for i in x))>=x for p in G))
    Z=rep(D);W=rep(M)
    out.update(symmetry=len(G),diamond_orbits=len(Z),double_triangle_orbits=len(W),D=Z,M=W)
    if a.perms:out["permutations"]=G
print(json.dumps(out,separators=(",",":")))
