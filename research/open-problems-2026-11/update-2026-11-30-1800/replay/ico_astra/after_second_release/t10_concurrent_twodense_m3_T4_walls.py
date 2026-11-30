"""T4 gives three active heights and at most five projected axes.
Exact oriented height-arrangement walls for sorted 0,1,infty,t,u with t<u<0.
Enumerate all possible choices of active projected axes including repeats."""
from itertools import product,combinations
from collections import Counter
import sympy as s
t,u=s.symbols('t u')
Q=((1,0),(1,1),(0,1),(1,t),(1,u))
D=lambda a,b:s.expand(Q[a][0]*Q[b][1]-Q[a][1]*Q[b][0])
P0={};seen=set();result={}
def cov(w):
 return list(sorted(set(x for x in w if any(x)),key=str))
for P in product(range(5),repeat=3):
 n=[(1,0,0),(0,1,0),(0,0,1)]
 for a,b in combinations(range(3),2):
  for i in range(5):
   h=[0]*3;h[a]=D(P[b],i);h[b]=-D(P[a],i);n.append(tuple(h))
 n.append((D(P[1],P[2]),-D(P[0],P[2]),D(P[0],P[1])))
 n=cov(n)
 for a,b,c in combinations(n,3):seen.add((a,b,c))
print('unique formal determinant boards',len(seen),flush=True)
P0=set()
for a,b,c in seen:
 f=s.expand(sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])for i in range(3)))
 if not f:continue
 r=s.Poly(f,t,u).primitive()[1]
 if r.LC()<0:r=-r
 P0.add(r.as_expr())
F={}
for p in P0:
 for f,m in s.factor_list(p,t,u)[1]:F[f]=F.get(f,0)+1
print('minor list',len(P0),'factors',sorted(map(str,F)),flush=True)
roots=set();lead=set()
for f in F:
 p=s.Poly(f,u)
 if p.degree()==0:
  if f.has(t):lead.add(f)
  continue
 if p.degree()!=1:print('nonlinear-in-second-parameter',f,flush=True)
 if p.degree()==1:
  a,b=p.all_coeffs()
  roots.add(s.cancel(-b/a))
 if a.has(t):lead.add(a)
R=list(roots)+[0,t]
print('second-axis wall graphs',sorted(map(str,roots)),flush=True)
extra=set()
for f,g in combinations(R,2):
 q=s.cancel(f-g);e,d=s.fraction(q)
 if not e:continue
 for h,m in s.factor_list(e,t)[1]+s.factor_list(d,t)[1]:extra.add(h)
for f in lead:
 for h,m in s.factor_list(f,t)[1]:extra.add(h)
print('first-axis critical factors',sorted(map(str,extra)),flush=True)
for f in sorted(extra,key=str):
 U=s.polys.polytools.intervals(f,eps=s.Rational(1,1000))
 print(f,U)
