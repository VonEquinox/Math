"""Exact H4 deformation wall rank via modular guesses certified in Q(phi)."""
from collections import Counter
from fractions import Fraction as F
from itertools import chain
from math import isqrt
import json
Z,O,B=(0,0),(1,0),(0,1)
def neg(x):return (-x[0],-x[1])
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def mul(x,y):
    a,b=x;c,d=y
    return a*c+b*d,a*d+b*c+b*d
def inv(x):
    a,b=map(F,x)
    n=a*a+a*b-b*b
    return (a+b)/n,-b/n
def sgn(x):
    a,b=x; a=2*a+b
    if not a or not b or (a>0)==(b>0):
        v=a or b
    else:
        v=(a*a-5*b*b)*(1 if a>0 else -1)
    return (v>0)-(v<0)
def ssum(xs):
    a=b=0
    for x,y in xs:a+=x;b+=y
    return a,b
def data():
    C=((None,neg(O),Z,Z),(neg(O),None,neg(O),Z),(Z,neg(O),None,neg(B)),(Z,Z,neg(B),None))
    I=tuple(tuple(O if i==j else Z for j in range(4)) for i in range(4))
    near=[[(j,C[j][i]) for j in range(4) if j!=i and C[j][i]!=Z] for i in range(4)]
    def image(M,i):
        return tuple(neg(add(x,ssum(mul(v,M[j][k]) for j,v in near[i]))) for k,x in enumerate(M[i]))
    G={I}; Q=[I]
    while Q:
        M=Q.pop()
        for i in range(4):
            N=M[:i]+(image(M,i),)+M[i+1:]
            if N not in G:G.add(N);Q.append(N)
    assert len(G)==14400
    rays=sorted(set(chain.from_iterable(G)))
    idx={v:i for i,v in enumerate(rays)}
    assert len(rays)==2640
    walls=set(); strict=set(); orb={idx[M[i]]:i for M in G for i in range(4)}
    for M in G:
        for i in range(4):
            term=[(idx[M[i]],O),(idx[image(M,i)],O)]
            term += [(idx[M[j]],v) for j,v in near[i]]
            (strict if i==2 else walls).add(tuple(sorted(term)))
    assert len(walls)==5520
    col_freq=Counter(k for r in walls for k,_ in r)
    col_layout=sorted(idx.values(),key=lambda j:(col_freq[j],j))
    inverse={j:i for i,j in enumerate(col_layout)}
    rows=sorted((tuple(sorted((inverse[j],v) for j,v in r)) for r in walls),key=lambda r:(len(r),r))
    return [rays[j] for j in col_layout],[orb[j] for j in col_layout],rows,[tuple(sorted((inverse[j],v) for j,v in r)) for r in strict]

def reduced(n,rows,p,a):
    B={}
    for row in rows:
        x={j:(u+a*v)%p for j,(u,v) in row}
        while x:
            i=min(x); c=x.pop(i)
            if i not in B:
                s=pow(c,-1,p)
                B[i]={j:(d*s)%p for j,d in x.items()}
                break
            for j,d in B[i].items():
                u=(x.get(j,0)-c*d)%p
                if u:x[j]=u
                elif j in x:del x[j]
    missing=[i for i in range(n) if i not in B]
    print('modular RREF',p,a,'rank',len(B),'free',missing,flush=True)
    V={}
    for i in range(n-1,-1,-1):
        if i not in B:
            V[i]=tuple(int(i==t) for t in missing)
            continue
        y=[0]*len(missing)
        for j,c in B[i].items():
            for k,v in enumerate(V[j]):y[k]=(y[k]-c*v)%p
        V[i]=tuple(y)
    return missing,[V[i] for i in range(n)]

def rat(t,m):
    if t==0:return F(0)
    limit=isqrt((m-1)//2);r0,r1=m,t;u0,u1=0,1
    while r1>limit:
        q=r0//r1;r0,r1=r1,r0-q*r1;u0,u1=u1,u0-q*u1
    if not 0<abs(u1)<=limit:raise ValueError(("cannot reconstruct",t,m,r1,u1))
    ans=F(r1,u1)
    if (ans.numerator-t*ans.denominator)%m:raise ValueError(("wrong reconstruction",t,m,ans))
    return ans

def check():
    rays,orb,rows,strict=data(); n=len(rays)
    p=1009;a=383; q=1019;b=494
    c,x=reduced(n,rows,p,a); j,y=reduced(n,rows,p,(1-a)%p)
    k,z=reduced(n,rows,q,b); l,w=reduced(n,rows,q,(1-b)%q)
    assert c==j==k==l and len(c)==9
    i1=pow(2*a-1,-1,p);i2=pow(2*b-1,-1,q);ip=pow(p,-1,q)
    def reconstruct(x,y,z,w):
        bp=(x-y)*i1%p;bq=(z-w)*i2%q
        ap=(x-a*bp)%p;aq=(z-b*bq)%q
        CRT=lambda u,v:u+p*((v-u)*ip%q)
        return rat(CRT(ap,aq),p*q),rat(CRT(bp,bq),p*q)
    basis=[tuple(reconstruct(*u) for u in zip(*g)) for g in zip(x,y,z,w)]
    for i,r in enumerate(c):
        assert basis[r]==tuple((F(int(j==i)),F(0)) for j in range(9))
    for row in rows:
        for k in range(9):
            assert ssum(mul(v,basis[j][k]) for j,v in row)==Z
    print('PASS 9 independent exact kernel vectors, 5520 rows / 2640 columns; exact rank 2631, translation-free dimension 5.')
    locate={r:i for i,r in enumerate(rays)}
    anti=[locate[tuple(map(neg,r))] for r in rays]
    trace=ssum(basis[anti[j]][i] for i,j in enumerate(c))
    assert trace==(-7,0) # 8-dimensional odd space, 1-dimensional even space
    print('Parity dimensions: even 1 (scaling), odd 8 (includes 4 translations).')
    unit=[tuple(O if i==j else Z for i in range(4)) for j in range(4)]
    for column in range(9):
        g=[add(v[column],neg(basis[anti[i]][column])) for i,v in enumerate(basis)]
        lin=[g[locate[e]] for e in unit]
        if any(v!=ssum(mul(c,x) for c,x in zip(q,lin)) for v,q in zip(g,rays)):
            break
    else:
        raise AssertionError('all odd vectors unexpectedly linear')
    assert all(g[i]==neg(g[anti[i]]) for i in range(n))
    # The support h_P(w lambda_j)=<lambda_j, lambda_3>, the third column of C^{-1}
    # when simple roots have squared norm 2.
    C=[[(2,0),(-1,0),Z,Z,O if i==2 else Z] for i in range(4)]
    C[0]=[(2,0),(-1,0),Z,Z,Z]
    C[1]=[(-1,0),(2,0),(-1,0),Z,Z]
    C[2]=[Z,(-1,0),(2,0),(0,-1),O]
    C[3]=[Z,Z,(0,-1),(2,0),Z]
    for i in range(4):
        C[i]=[mul(u,inv(C[i][i])) for u in C[i]]
        for j in range(4):
            if i!=j:
                z=C[j][i]
                C[j]=[add(v,neg(mul(z,u))) for u,v in zip(C[i],C[j])]
    h=[C[i][-1] for i in orb]
    dot=lambda r,v:ssum(mul(x,v[i]) for i,x in r)
    assert all(dot(r,h)==dot(r,g)==Z for r in rows)
    assert all(sgn(dot(r,h))>0 for r in strict)
    step=F(1)
    while True:
        a=[add(mul((F(1,2),0),v),mul((step,0),u)) for v,u in zip(h,g)]
        if all(sgn(dot(r,a))>=0 for r in strict):
            break
        step/=2
    assert all(dot(r,a)==Z for r in rows)
    assert all(add(a[i],a[anti[i]])==h[i] for i in range(n))
    print('PASS explicit H4 A-A=P with support h/2+epsilon*g; odd basis index',column,'epsilon',step,'all active and all',len(strict),'inactive walls audited.')

if __name__=='__main__':check()
