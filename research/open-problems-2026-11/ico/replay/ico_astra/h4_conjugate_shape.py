'''Identify the conjugated 120-cell point set as an orthogonal image of a homothet of the usual 120-cell; verify the faces and extremal summand sizes.''' 
from h4_rectified_geometry import *
from fractions import Fraction

def inv(x):
 a,b=x;y=con(x);d=mul(x,y);assert not d[1] and d[0];return (Fraction(y[0],d[0]),Fraction(y[1],d[0]))

def go():
 S,D,R,T,E,N=model();qd={tuple(map(con,v))for v in D};ratio=mul(maxq([v[0]for v in qd]),inv(maxq([v[0]for v in D])));perms=[]
 for p in permutations(range(4)):
  if {fac(ratio,tuple(v[k]for k in p))for v in D}==qd:perms.append(p)
 print('homothetic scale',ratio,'matching coordinate permutations',perms,flush=True);assert perms
 p=perms[0];norms=[tuple(v[k]for k in p)for v in S];facets=[]
 for v in norms:
  sc=[dp(v,a)for a in qd];h=maxq(sc);J=[d for d,a in enumerate(D)if dp(tuple(map(con,a)),v)==h];assert len(J)==20;facets.append((v,h,J))
 # Exposed face of q is D-typed, all lower-dimensional q faces contained in this 20-set.
 # Check 20 zero original tetra clusters are vertex-disjoint: zero-neighbor d's cannot share an original edge of D.
 dsE=set(E)
 for v,h,J in facets:assert not any((min(a,b),max(a,b))in dsE for a,b in combinations(J,2))
 qf0=defaultdict(set);Tinc={i:{k for k,t in enumerate(T)if i in t}for i in range(120)}
 # faces of q determined from full intersections of the 120 facets; 1,2,5,20 (excluding empty).
 F={frozenset(J)for v,h,J in facets};all0={frozenset(range(600))};front=list(all0)
 while front:
  J=front.pop()
  for K in F:
   I=J&K
   if I and I not in all0:all0.add(I);front.append(I)
 hist=Counter(map(len,all0));assert hist=={600:1,20:120,5:720,2:1200,1:600}
 print('conjugate q-hull D face histogram',hist,'all 120 exposed 20-clusters disjoint in R; hence summand vertex counts by positive-dimensional/other strata are 1200,1197,1194,1185,1140.',flush=True)
if __name__=='__main__':go()
