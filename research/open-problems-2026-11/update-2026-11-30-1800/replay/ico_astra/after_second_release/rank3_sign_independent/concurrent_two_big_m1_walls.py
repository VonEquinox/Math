"""Completeness of transverse height minors with one exotic 2D projection."""
from itertools import combinations, permutations
from fractions import Fraction as F
from math import gcd
from pathlib import Path
import sympy as S
P=Path(__file__).resolve().parent
t=S.Symbol('t')
I0=((1,0),(0,1),(-1,-1),(1,t))
def E(a,b):return I0[a][0]*I0[b][1]-I0[a][1]*I0[b][0]
def catalogue(p):
 D=len(p)
 N=set(tuple(int(i==j)for i in range(D))for j in range(D))
 for i,j in combinations(range(D),2):
  for a in range(3 if 3 in p else 4):
   s=[0]*D;s[i]=E(p[j],a);s[j]=-E(p[i],a)
   if any(s):N.add(tuple(s))
 for i,j,k in combinations(range(D),3):
  s=[0]*D;s[i]=E(p[j],p[k]);s[j]=-E(p[i],p[k]);s[k]=E(p[i],p[j])
  if any(s):N.add(tuple(s))
 return N

def det(A):
 if len(A)==3:
  (a,b,c),(d,e,f),(g,h,i)=A
  return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
 r=0
 for i,v in enumerate(A[0]):
  if v:r+=(-1)**i*v*det(tuple(z[:i]+z[i+1:]for z in A[1:]))
 return r
def calc(p):
 D=len(p);M=sorted(catalogue(p),key=str)
 K=[tuple(tuple(int(S.sympify(a).subs(t,j))for a in b)for b in M)for j in range(D+1)]
 x=set()
 for Q in combinations(range(len(M)),D):
  y=tuple(det(tuple(v[j]for j in Q))for v in K)
  g=gcd(*y)
  if not g:continue
  y=tuple(a//g for a in y)
  if next(a for a in y if a)<0:y=tuple(-a for a in y)
  x.add(y)
 r=set();f=set()
 for y in x:
  a=S.interpolate(tuple(enumerate(y)),t)
  for q,e in S.factor_list(a,t)[1]:
   f.add(q)
   for z in S.Poly(q,t).real_roots():
    assert z.is_Rational,p
    r.add(F(z))
 return len(M),len(x),f,r
Q=set()
for p in ((0,0,0,1),(0,0,0,2),(0,0,1,2),(0,1,1,2),(0,1,2,2),(0,1,2,3)):
 n,m,f,r=calc(p)
 print('active quotient axes',p,'forms',n,'minors',m,'factors',sorted(map(str,f)),'roots',sorted(r),flush=True)
 Q|=r
print('all real projective walls',sorted(Q),flush=True)
assert Q=={F(-1),F(0),F(1,2),F(1),F(2)},Q
