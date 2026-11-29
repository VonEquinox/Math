"""Independent audit: exact integer arithmetic; imports only the explicit certificate."""
from itertools import combinations, product
from collections import Counter
from fractions import Fraction
from pathlib import Path
import json
# Integer coordinates (a,b) mean a+b sqrt(5).
Z=(0,0)
def plus(x,y): return (x[0]+y[0],x[1]+y[1])
def minus(x,y): return (x[0]-y[0],x[1]-y[1])
def times(x,y): return (x[0]*y[0]+5*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def sgn(x):
    a,b=x
    if not a or not b or (a>0)==(b>0):
        v=a or b
    else:
        v=(a*a-5*b*b)*(1 if a>0 else -1)
    return (v>0)-(v<0)
class SumOrder:
    def __init__(self,x): self.x=x
    def __lt__(self,z): return sgn(minus(self.x,z.x))<0
def sub(x,y): return tuple(map(minus,x,y))
def add(x,y): return tuple(map(plus,x,y))
def dot(x,y):
    u,v,w=map(times,x,y)
    return plus(plus(u,v),w)
def cross(x,y):
    return tuple(minus(times(x[i],y[j]),times(x[j],y[i])) for i,j in ((1,2),(2,0),(0,1)))
S=64 # common scaling
I=[]
for s,t in product((-1,1), repeat=2):
    p=(Z,(S*t//2,S*t//2),(S*s,0))
    I += [p[i:]+p[:i] for i in range(3)]
dist=(4*S*S,0)
P={add(a,b) for a,b in combinations(I,2) if dot(sub(a,b),sub(a,b))==dist}
assert len(P)==30
cert=json.loads(Path(__file__).with_name('minkowski_nonhomothetic.json').read_text())
def Q(z):
    a,b=map(Fraction,z)
    u,v=S*(a+b/2),S*b/2
    assert u.denominator==v.denominator==1
    return int(u),int(v)
A,B=[[tuple(map(Q,row)) for row in cert[k]] for k in ('A','B')]
V=list(map(add,A,B))
assert len(A)==len(B)==len(set(A))==len(set(B))==30 and set(V)==P
F={}
for i,j,k in combinations(range(30),3):
    q=cross(sub(V[j],V[i]),sub(V[k],V[i]))
    if all(t==Z for t in q): continue
    h=dot(q,V[i])
    d=[sgn(minus(h,dot(q,x))) for x in V]
    if -1 in d:
        if 1 in d: continue
        q=tuple(minus(Z,t) for t in q);h=minus(Z,h);d=[-x for x in d]
    F.setdefault(frozenset(i for i,t in enumerate(d) if t==0),(q,h))
assert Counter(map(len,F))=={3:20,5:12}
for face,(q,h) in F.items():
    ha=max((dot(q,a) for a in A),key=lambda x:SumOrder(x))
    hb=max((dot(q,b) for b in B),key=lambda x:SumOrder(x))
    assert plus(ha,hb)==h
    assert all(d==0 if i in face else d==1 for i,a in enumerate(A) for d in [sgn(minus(ha,dot(q,a)))])
    assert all(d==0 if i in face else d==1 for i,b in enumerate(B) for d in [sgn(minus(hb,dot(q,b)))])
    for a,b in product(A,B):
        assert sgn(minus(h,dot(q,add(a,b))))>=0
edges={tuple(sorted(f&g)) for f,g in combinations(F,2) if len(f&g)==2}
assert len(edges)==60
e=sorted(edges)
def ratio(X,i,j):
    dv=sub(V[j],V[i]); dx=sub(X[j],X[i])
    k=next(k for k,t in enumerate(dv) if t!=Z)
    return dx[k],dv[k]
for X in (A,B):
    a,b=ratio(X,*e[0])
    witnesses=[ij for ij in e if (lambda c,d: times(a,d)!=times(b,c))(*ratio(X,*ij))]
    assert witnesses
    print('Unequal edge ratios:',e[0],witnesses[0],ratio(X,*e[0]), ratio(X,*witnesses[0]))
print('PASS regular geometry from icosahedral edge centers; all 32 facet support values add; all 28,800 mixed sums; both summands nonhomothetic.')
small=json.loads(Path(__file__).with_name('minkowski_twenty_points.json').read_text())
C={tuple(map(Q,x)) for x in small['V']}
assert len(C)==20
D={sub(x,y) for x,y in product(C,C)}
assert P<=D
for x,y in product(C,C):
    z=sub(x,y)
    assert all(sgn(minus(h,dot(q,z)))>=0 for q,h in F.values())
assert len(C)<len(V) # not homothetic even if C includes redundant points
print('PASS compact certificate: 20 points, all 400 differences x 32 halfspaces, all 30 hull vertices appear as differences.')
