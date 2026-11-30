"""Independent cylindrical determinant CAD for all 7+3 single-kernel cases.

No barycentric formulas or special same-kernel anchoring are used. Recover
all signs through rational polynomial factor, leading coeff, discriminant,
and pair resultant projection with the literal first-coordinate charts.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import sympy as S

BASE=Path(__file__).resolve().parent.parent
R=tuple(tuple((i==k)-(j==k) for k in range(3)) for i,j in combinations(range(4),2))
U=S.symbols('u v w')
u,v,w=U

def cross(a,b):
    x,y,z=a; s,t,q=b
    return y*q-z*t,z*s-x*q,x*t-y*s
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def det(a,b,c):return dot(cross(a,b),c)
def sgn(a):return (a>0)-(a<0)
def chord(j,t):
    h=[0]*4
    a,b,c=[i for i in range(4) if i!=j]
    h[a],h[b],h[c]=1,t,-1-t
    return tuple(h[:3])
def independent_key(tr):
    z=R+tr
    signs=tuple(sgn(det(*h)) for h in combinations(z,3))
    return signs+tuple(sgn(dot(a,b)) if not any(cross(a,b)) else 0 for a,b in combinations(tr,2))
def exact_section(Q0):
    g=sorted(Q0)
    if not g:return [Q(0)]
    return [g[0]-1,g[-1]+1,*g,*[(a+b)/2 for a,b in zip(g,g[1:])]]

@lru_cache(None)
def factorize(a,gens):
    P=S.Poly(a,*gens)
    if P.is_zero:return ()
    return tuple(q.monic().as_expr() for q,_ in P.factor_list()[1] if q.total_degree())

def allfactor(seq,gens):
    return sorted({p for x in seq for p in factorize(S.expand(x),gens)},key=str)

def project(F,g,others):
    seq=[]
    dep=[]
    for f in F:
        p=S.Poly(f,g)
        if p.degree()<=0:
            seq.append(f);continue
        dep.append(p)
        seq.extend(p.all_coeffs())
        if p.degree()>1:seq.append(p.discriminant())
    for p,q in combinations(dep,2):seq.append(p.resultant(q))
    return allfactor(seq,others)

def exact_roots(F,g,values):
    x={Q(-1),Q(0)}
    for f in F:
        p=S.Poly(f.subs(values),g)
        if p.is_zero or p.degree()==0:continue
        if p.degree()==1:
            a,b=p.all_coeffs()
            x.add(Q(b/a)*-1)
            continue
        for r in p.real_roots():
            assert r.is_Rational,(f,values,p.as_expr(),r)
            x.add(Q(r))
    return x

def cad(A):
    Z=tuple(chord(j,t) for j,t in zip(A,U))
    # Differences for duplicated kernels explicitly encode ordered/equal
    # slots and the only possible parallel pairs; exclude root directions.
    inputF=[*U,*[x+1 for x in U],
            *[U[j]-U[i] for i,j in combinations(range(3),2) if A[i]==A[j]]]
    inputF.extend(det(a,b,c) for a,b,c in combinations(R+Z,3))
    third=allfactor(inputF,U)
    second=project(third,w,(u,v))
    first=project(second,v,(u,))
    xroots=exact_roots(first,u,{})
    sections=set()
    for x in exact_section(xroots):
        if x in (-1,0):continue
        sx={u:S.Rational(x)}
        for y in exact_section(exact_roots(second,v,sx)):
            if y in (-1,0) or (A[0]==A[1] and x>y):continue
            sy={**sx,v:S.Rational(y)}
            for z in exact_section(exact_roots(third,w,sy)):
                if z in (-1,0) or (A[1]==A[2] and y>z):continue
                D=tuple(chord(j,t) for j,t in zip(A,(x,y,z)))
                for sig in product((1,-1),repeat=3):
                    sections.add(independent_key(tuple(tuple(s*e for e in d) for s,d in zip(sig,D))))
    return xroots,sections,(len(third),len(second),len(first))

code=(BASE/'t10_s3_four_singleton_7root.py').read_text().split('\nB=set()\n',1)[0]
P={'__file__':str(BASE/'t10_s3_four_singleton_7root.py')}
exec(code,P)
total=0;max_coord=0
for A in combinations_with_replacement(range(4),3):
    xroots,actual,polys=cad(A)
    expect={}
    for X in P['board'](*A):P['attach'](expect,X)
    for q in expect.values():max_coord=max(max_coord,*map(abs,q))
    expect=set(expect)
    assert actual==expect,(A,len(actual),len(expect),len(actual-expect),len(expect-actual))
    total+=len(actual)
    print('kernel tuple',A,'outer CAD cuts',sorted(xroots),'polynomial counts',polys,
          'matched sign panels',len(actual),flush=True)
assert 6*max_coord**3 < 2**31
print('PASS exact determinant CAD equals special sweep; panels',total,
      'max abs representative coordinate',max_coord, 'safe cubical det bound',6*max_coord**3)
