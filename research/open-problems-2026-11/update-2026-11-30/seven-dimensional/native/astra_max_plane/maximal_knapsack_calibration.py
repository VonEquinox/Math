#!/usr/bin/env python3
"""Construct a positive inclusion-maximal Boolean hyperplane with #SAT as a single hitting layer.
All coefficients are rational, represented with one integer denominator. The explicit square incidence
matrix (rows given as 0-based supports) certifies maximality, not just a numerical rank.
JSON input: {"variables":3,"clauses":[[1,-2,3],[-1],[2,3]]}; output can be saved independently.
"""
from fractions import Fraction as F
from math import comb,factorial,prod
from itertools import product
import sys,json

def fixed_knapsack(v,cs):
    cs=[list(z) for z in cs]
    if not all(1<=abs(j)<=v for C in cs for j in C) or not all(len(C)<=3 for C in cs):raise ValueError('invalid 3CNF')
    while v+len(cs)<9:v+=1;cs.append([v])
    k=len(cs);T=sum(10**i for i in range(v+k))+4*sum(10**i for i in range(v+k,v+2*k));a=[]
    for j in range(1,v+1):
        for val in (0,1):
            a.append(10**(j-1)+sum(10**(v+k+s)*sum((lit>0)==val for lit in C if abs(lit)==j) for s,C in enumerate(cs)))
    for s in range(k):
        for j in (1,2,3):a.append(10**(v+s)+j*10**(v+k+s))
    return a,T,v+k

def calibrate(a,T,ell,M=None):
    if ell<9 or min(a)<1 or T<=0:raise ValueError('positive inputs and layer >=9 required')
    if M is None:M=10**len(str(100*ell*(sum(a)+T+1)))
    Q=ell*M+T;den=4*Q;numerator=[];rows=[];hard=[];Y={};cp={}
    def lab(x):
        assert 0<x<den
        numerator.append(x);return len(numerator)-1
    def hit(*ids):
        assert len(set(ids))==len(ids) and sum(numerator[j] for j in ids)==den
        rows.append(ids)
    A=[lab(Q) for _ in range(4)];ab=lab(3*Q)
    for x in A:hit(x,ab)
    hit(*A)
    Y[0]=A[0];Y[1]=lab(Q+1)
    def dup(i):
        if i not in cp:
            bar=lab(den-numerator[i]);clone=lab(numerator[i]);hit(i,bar);hit(clone,bar);cp[i]=clone
        return cp[i]
    def add(i,j):
        assert i in Y and j in Y and i+j<=Q
        if i+j in Y:return i+j
        l=Y[i];r=dup(l) if i==j else Y[j]
        Y[i+j]=lab(Q+i+j);aux=lab(2*Q-i-j);hit(l,r,aux);hit(Y[i+j],A[0],aux)
        return i+j
    def times(i,d):
        assert d>=1
        k=i
        for j in range(1,d):k=add(k,i)
        return k
    L=len(str(Q));power=1
    for i in range(1,L):power=times(power,10)
    def digits(j):
        y=0
        for i,ch in enumerate(str(j)[::-1]):
            if ch!='0':
                v=times(10**i,int(ch));y=v if not y else add(y,v)
        assert y==j
        return y
    digits(Q);halfbar=lab(2*Q);hit(A[0],A[1],halfbar);hit(Y[Q],halfbar)
    for x in a:
        t=4*(M+x);digits(t);h=lab(t);z=lab(3*Q-t);hit(h,A[0],z);hit(Y[t],z);hard.append(h)
    assert len(rows)==len(numerator)
    ref=set(hard);ming=min(numerator[i] for i in hard);calmin=min(s for i,s in enumerate(numerator) if i not in ref)
    assert (ell+1)*ming>den and (ell-1)*ming+calmin>den and calmin>=Q
    return dict(denominator=den,numerators=numerator,rank_rows=rows,hard_indices=hard,layer=ell,Q=Q,hard_count=len(a),expected_determinant_absolute=den)

def determinant_mod(C,prime=1000003):
    n=len(C['numerators']);A=[{j:1 for j in row} for row in C['rank_rows']];ans=1
    for col in range(n):
        pivot=next((i for i in range(col,n) if A[i].get(col,0)%prime),None)
        if pivot is None:return 0
        if pivot!=col:A[col],A[pivot]=A[pivot],A[col];ans=-ans
        row=A[col];lead=row[col]%prime;ans=ans*lead%prime;inv=pow(lead,prime-2,prime)
        for i in range(col+1,n):
            z=A[i].get(col,0)*inv%prime
            if z:
                for j,v in row.items():
                    t=(A[i].get(j,0)-z*v)%prime
                    if t:A[i][j]=t
                    else:A[i].pop(j,None)
    return ans%prime

def recover_layer(values,n_base,ell):
    """Exact interpolation of A_ell from l weights of unit paddings at N=n_base,...; n_base is initial pre-padding dimension."""
    assert len(values)==ell
    xs=[];ys=[];at=ell-1
    for N,w in values:
        xs.append(N);ys.append(prod(N-j for j in range(ell))*(w-F(N-n_base,N)))
    return sum(y*prod(F(at-b,a-b) for b in xs if b!=a) for a,y in zip(xs,ys))/factorial(ell-1)

if __name__=='__main__':
    a=json.loads(sys.argv[1]) if len(sys.argv)>1 else json.load(sys.stdin)
    K=fixed_knapsack(a['variables'],a['clauses']);C=calibrate(*K);print(json.dumps(C,separators=(',',':')))
