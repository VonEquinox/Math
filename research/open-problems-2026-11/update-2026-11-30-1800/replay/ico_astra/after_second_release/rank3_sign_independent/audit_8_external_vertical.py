"""Independent rational vertical-line CAD for the external partner, not extreme rays.

The only retained degree-one t roots come from a fixed pair normal and a
moving normal. The exact multilinear factorization for all omitted minors
is checked at the polynomial coefficient level.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from collections import Counter
from math import gcd, lcm

BASE=Path(__file__).resolve().parent.parent
R=tuple(tuple((i==k)-(j==k) for k in range(3)) for i,j in combinations(range(4),2))

def inner(u,v): return sum(a*b for a,b in zip(u,v))
def outer(u,v):
    a,b,c=u;d,e,f=v
    return b*f-c*e,c*d-a*f,a*e-b*d
def vol(u,v,w): return inner(outer(u,v),w)
def sign(x): return (x>0)-(x<0)
def independent_key(x,y):
    r=R+(x,y)
    return tuple(sign(vol(r[i],r[j],r[k])) for i,j,k in combinations(range(8),3))
def chord(j,t):
    h=[None]*4
    a,b,c=[i for i in range(4) if i!=j]
    h[j],h[a],h[b],h[c]=Q(0),Q(1),t,-1-t
    return tuple(h[:3])
def section(points):
    x=sorted(set(points))
    if not x:return [Q(0)]
    return [x[0]-1,x[-1]+1,*x,*[(a+b)/2 for a,b in zip(x,x[1:])]]
def ray(u):
    d=lcm(*(Q(x).denominator for x in u))
    v=tuple(int(x*d) for x in u)
    g=gcd(*v)
    return tuple(a//g for a in v) if g else v

N0=tuple(dict.fromkeys(ray(outer(r,s)) for r,s in combinations(R,2)))
assert len({min(u,tuple(-q for q in u)) for u in N0})==7

def arrangement(x):
    normal=N0+tuple(ray(outer(r,x)) for r in R)
    fix={u for u in normal if any(u)}
    # Affine chart y=(1,a,b) is exhaustive up to the sign of y_0,
    # since an exterior y has all its four coordinates nonzero.
    U=set()
    for c0,c1,c2 in fix:
        if c2==0 and c1:U.add(-Q(c0,c1))
    for (a,b,c),(d,e,f) in combinations(fix,2):
        if c and f and b*f-c*e:U.add(Q(c*d-a*f,b*f-c*e))
    yy=set()
    for u in section(U):
        V={-(c0+c1*u)/c2 for c0,c1,c2 in fix if c2}
        for v in section(V):
            if u and v and 1+u+v:
                for s,t in product((1,-1),repeat=2):
                    q=tuple(s*a for a in x)
                    z=(t,t*u,t*v)
                    yy.add(independent_key(q,z))
    return yy

def roots_x(j):
    # Construct the t polynomials using multilinearity of 3x3 volume.
    x=chord(j,Q(0));t=tuple(v-u for u,v in zip(x,chord(j,Q(1))))
    C=tuple((u,(0,0,0)) for u in N0)+tuple((outer(r,x),outer(r,t)) for r in R)
    candidates={Q(-1),Q(0)}
    for a,b,c in combinations(range(len(C)),3):
        coef=[Q(0)]*4
        for i,k,l in product(range(2),repeat=3):
            coef[i+k+l]+=vol(C[a][i],C[b][k],C[c][l])
        if not any(coef):continue
        # Strip every possible physical branch endpoint factor t, t+1.
        while len(coef)>1 and not coef[-1]:coef.pop()
        for alpha in [Q(0),Q(-1)]:
            while len(coef)>1 and not sum(c*alpha**n for n,c in enumerate(coef)):
                rev=[coef[-1]]
                for h in coef[-2:0:-1]:rev.append(h+alpha*rev[-1])
                assert coef[0]+alpha*rev[-1]==0
                coef=rev[::-1]
        assert len(coef)<=2,(j,a,b,c,coef)
        if len(coef)==2:candidates.add(-coef[0]/coef[1])
    return candidates

# Extract only function definitions / constants from production. Do not run
# executable and do not recreate or overwrite any original result file.
s=(BASE/'t10_s3_four_singleton_8root_external.py').read_text().split('\nE={}\nfor k in range(4):',1)[0]
P={'__file__':str(BASE/'t10_s3_four_singleton_8root_external.py')}
exec(s,P)

total=0;max_coord=0
for j in range(4):
    ts=roots_x(j);alt=set();prod=set()
    for t in section(ts):
        if t in (-1,0):continue
        alt.update(arrangement(chord(j,t)))
        x=P['as_int'](P['zz'](j,t))
        for y in P['cells'](x).values():
            max_coord=max(max_coord,*map(abs,x),*map(abs,y))
            for t0 in (-1,1):
                prod.add(independent_key(tuple(t0*u for u in x),y))
    assert alt==prod,(j,len(prod),len(alt),len(alt-prod),len(prod-alt))
    total+=len(alt)
    print('single kernel',j,'exact critical t',sorted(ts),'matched oriented sign panels',len(alt))
print('PASS vertical sweep = extreme ray sweep; panels',total,'max representative abs coordinate',max_coord)
