"""Stand-alone exact certificate; Python standard library only, no input files."""
from itertools import combinations, product
from collections import Counter

Z, ONE, PHI = (0, 0), (1, 0), (0, 1)
def add(x,y):
    return x[0]+y[0], x[1]+y[1]
def neg(x):
    return -x[0], -x[1]
def sub(x,y):
    return add(x,neg(y))
def mul(x,y):
    a,b=x; c,d=y
    return a*c+b*d, a*d+b*c+b*d
def sign(x):
    a,b=x
    # 2(a+b*phi)=(2a+b)+b*sqrt(5).
    a=2*a+b
    if not a or not b or (a>0)==(b>0):
        v=a or b
    else:
        v=(a*a-5*b*b)*(1 if a>0 else -1)
    return (v>0)-(v<0)
def vadd(x,y):
    return tuple(map(add,x,y))
def vsub(x,y):
    return tuple(map(sub,x,y))
def dot(x,y):
    p,q,r=map(mul,x,y)
    return add(p,add(q,r))
def cross(x,y):
    return tuple(sub(mul(x[i],y[j]),mul(x[j],y[i])) for i,j in ((1,2),(2,0),(0,1)))

# P consists of twice the centers of the length-two edges of a regular icosahedron.
I=[]
for s,t in product((-1,1),repeat=2):
    p=(Z,(0,s),(t,0))
    I += [p[i:]+p[:i] for i in range(3)]
V=sorted({vadd(x,y) for x,y in combinations(I,2) if dot(vsub(x,y),vsub(x,y))==(4,0)})
assert len(V)==30
facets={}
for a,b,c in combinations(V,3):
    q=cross(vsub(b,a),vsub(c,a))
    if q==(Z,Z,Z):
        continue
    h=dot(q,a)
    signs=[sign(sub(h,dot(q,x))) for x in V]
    if -1 in signs and 1 in signs:
        continue
    if -1 in signs:
        q=tuple(map(neg,q)); h=neg(h)
    facets.setdefault(tuple(i for i,z in enumerate(signs) if z==0),(q,h))
assert Counter(map(len,facets))=={3:20,5:12}

# Choose the axis through one icosahedron vertex. This is a fivefold axis
# perpendicular to the pentagonal facet arising from its incident edges.
axis=I[0]
up={x for x in V if sign(dot(axis,x))>0}
scale=lambda t,x:tuple(mul(t,z) for z in x)
tau=(-1,1)
minus_tau_squared=(-2,1)
A={scale(t,x) for t in (tau,minus_tau_squared) for x in up}
assert len(up)==10 and len(A)==20
D={vsub(x,y) for x,y in product(A,A)}
assert set(V)<=D
assert all(sign(sub(h,dot(q,d)))>=0 for q,h in facets.values() for d in D)
print("PASS A-A=P, with A=conv(τ V_+ ∪ -τ² V_+), τ=(√5-1)/2.")
