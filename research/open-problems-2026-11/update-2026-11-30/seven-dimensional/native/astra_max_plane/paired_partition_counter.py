#!/usr/bin/env python3
"""Exact simultaneous cyclic set partitions from NONNEGATIVE port rows p=1-a.
Any number of rows. Inactive labels (zero in every row) are compressed.
Entry count is labelled: equal rows/columns do not identify permutations.
"""
from math import factorial,comb,prod
from functools import lru_cache
from fractions import Fraction

def falling(x,r):
    return 0 if r<0 or r>x else prod(range(x-r+1,x+1))

def coefficients(rows):
    if not rows:raise ValueError('at least one row is required')
    n=len(rows[0]);E=sum(rows[0])
    if not all(len(R)==n and sum(R)==E and all(isinstance(v,int) and v>=0 for v in R) for R in rows):raise ValueError('rows must be nonnegative integral with one total')
    if not 0<=E<n:raise ValueError('require m=N-E>=1')
    active=[j for j in range(n) if any(R[j] for R in rows)]
    s=len(active);inactive=n-s
    if s>2*E:return {},inactive
    P=[]
    for R in rows:
        vals=[R[i] for i in active];ss=[0]*(1<<s)
        for x in range(1,1<<s):
            b=x&-x;ss[x]=ss[x-b]+vals[b.bit_length()-1]
        P.append(ss)
    weight=[0]*(1<<s)
    for x in range(1,1<<s):
        u=P[0][x];g=u+1-x.bit_count()
        if g>=0 and all(R[x]==u for R in P[1:]):weight[x]=factorial(u)//factorial(g)
    @lru_cache(None)
    def f(x):
        if not x:return (1,)
        a=x&-x;z=x-a;y=z;out=[0]*(x.bit_count()+1)
        while True:
            C=y|a;w=weight[C]
            if w:
                for k,v in enumerate(f(x^C)):out[k+1]+=w*v
            if not y:break
            y=(y-1)&z
        return tuple(out)
    return {E+k-s:v for k,v in enumerate(f((1<<s)-1))if v},inactive

def evaluate_raw(co,h):
    return sum(v*falling(h,j) for j,v in co.items())

def count(rows,added=0):
    co,h=coefficients(rows);return evaluate_raw(co,h+added)

def padding_coefficients(rows):
    """Dictionary degree i -> exact coefficient of (t)_i after adjoining t zero-port labels."""
    co,h=coefficients(rows);upper=max(co,default=-1)
    return {i:z for i in range(upper+1)if(z:=sum(comb(j,i)*v*falling(h,j-i)for j,v in co.items() if j>=i))}

def fixed_m(rows):
    """Number of labelled-colour assignments times weights / m!, tracking first m-1 bins."""
    if not rows:raise ValueError
    n=len(rows[0]);E=sum(rows[0]);m=n-E;d=len(rows)
    if not (m>=1 and all(len(R)==n and sum(R)==E and all(isinstance(v,int) and v>=0 for v in R) for R in rows)):raise ValueError
    width=d+1
    D={(0,)*((m-1)*width):1}
    for i in range(n):
        C={};inc=(1,)+tuple(R[i] for R in rows)
        for st,num in D.items():
            C[st]=C.get(st,0)+num # last colour
            for j in range(m-1):
                h=j*width;T=st[:h]+tuple(x+y for x,y in zip(st[h:h+width],inc))+st[h+width:]
                C[T]=C.get(T,0)+num
        D=C
    tot=0
    for st,z in D.items():
        boxes=list(zip(*(iter(st),)*width));last=tuple(x-sum(y[j]for y in boxes)for j,x in enumerate((n,)+(E,)*d))
        boxes.append(last)
        if all(x[0]>=1 and all(u==x[0]-1 for u in x[1:])for x in boxes):tot+=z*prod(factorial(x[0]-1)for x in boxes)
    assert tot%factorial(m)==0;return tot//factorial(m)

if __name__=='__main__':
    import argparse,json
    ap=argparse.ArgumentParser();ap.add_argument('rows',help='JSON array of nonnegative port rows, each summing to N-m')
    ap.add_argument('--pad',type=int,default=0);ap.add_argument('--polynomial',action='store_true');A=ap.parse_args()
    rows=json.loads(A.rows)
    if A.polynomial:print(json.dumps(padding_coefficients(rows),sort_keys=True))
    else:print(count(rows,A.pad))
