"""All determinant wall factors for four quotient axes and three active heights.
We include all possible absent transverse directions, so this is a safe superset
of complete orientation partitions. Sympy only factors small exact polynomials."""
from itertools import product,combinations
from collections import Counter
import sympy as s
t=s.Symbol("t")
Q=((1,0),(1,1),(0,1),(1,t))
D=lambda a,b:s.expand(Q[a][0]*Q[b][1]-Q[a][1]*Q[b][0])
outer=Counter(); nonzero=set();roots=set()
for P in product(range(4),repeat=3):
    n=[(1,0,0),(0,1,0),(0,0,1)]
    for a,b in combinations(range(3),2):
        for i in range(4):
            v=[0]*3
            v[a]=D(P[b],i);v[b]=-D(P[a],i)
            n.append(tuple(v))
    n.append((D(P[1],P[2]),-D(P[0],P[2]),D(P[0],P[1])))
    n=sorted(set(x for x in n if any(x)),key=str)
    for a,b,c in combinations(n,3):
        k=s.expand(sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])for i in range(3)))
        if not k:continue
        f=s.Poly(k,t).primitive()[1]
        if f.LC()<0:f=-f
        nonzero.add(f.as_expr())
for x in sorted(nonzero,key=str):
    fac=s.factor_list(x,t)[1]
    for f,e in fac:
        outer[f]+=1
        for r in s.polys.polytools.intervals(f):
            lo,hi=r[0]
            if hi>=0:continue
            assert lo==hi
            roots.add(lo)
print('full minor polynomial set',len(nonzero),'factors',list(sorted(map(str,outer))))
print('all negative wall roots',sorted(roots))
assert roots=={-1}
assert {str(x)for x in outer} == {"2*t - 1","t","t + 1","t - 1","t - 2"}
