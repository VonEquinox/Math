"""Discover and strictly verify the 6-dimensional fractional nonunit frontier.
The final certificate contains only rational prices and rational primal assignments.
Every equality used in the theorem is checked by Fraction, not by scipy statuses."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
import sys,json
ROOT=Path(__file__).resolve().parent
V=[s for s in range(1,128) if s.bit_count()<=3];SIZE=(7,21,35)
def classes(path):
 Q={}
 for l in Path(path).open():
  d,w,*a=map(int,l.split());B=[s.bit_count() for s in V if sum(v for i,v in enumerate(a) if s>>i&1)==d];t=tuple(B.count(i) for i in (1,2,3));assert w==sum(x*y for x,y in zip(t,(10,2,1)));Q[t]=int(w!=60)
 return Q
T={}
def check(price):
 a,b,c,h=price;return min(h-a*t[0]-b*t[1]-c*t[2]-k for t,k in T.items())>=0
def linear(u):return u[-1],sum(x*n for x,n in zip(u,SIZE))
def at(u,r):a,q=linear(u);return a-q*r
def dec(x):return F(float(x)).limit_denominator(200000)
def discover():
 import scipy.optimize as O
 A=[(*t,-1) for t in T];rhs=[-T[t] for t in T];ends=(F(0),F(20,49))
 def solve(r):
  q=O.linprog([-n*float(r) for n in SIZE]+[1],A_ub=A,b_ub=rhs,bounds=[(0,None)]*3+[(None,None)],method='highs')
  p=tuple(map(dec,q.x));assert check(p)
  v={t:dec(-z) for t,z in zip(T,q.ineqlin.marginals) if z< -1.e-9}
  return p,v
 S=set()
 for i in range(101):
  u,_=solve(ends[1]*i/100);S.add(u)
 for _ in range(6):
  x={*ends}
  for p,q in combinations(S,2):
   a,b=linear(p);c,d=linear(q)
   if b!=d and ends[0]<(z:=(a-c)/(b-d))<ends[1]:x.add(z)
  x=sorted(x);adds={solve(r)[0] for a,b in zip(x,x[1:]) for r in ((a+b)/2,)}
  if adds<=S:break
  S|=adds
 # Active regions from candidate dual face envelopes.
 br=sorted(set(ends)|{(a[0]-b[0])/(a[1]-b[1]) for a,b in combinations(map(linear,S),2) if a[1]!=b[1] and ends[0]<(a[0]-b[0])/(a[1]-b[1])<ends[1]})
 pieces=[]
 for low,hi in zip(br,br[1:]):
  u=min(S,key=lambda q:at(q,(low+hi)/2))
  if pieces and linear(u)==linear(pieces[-1][2]):pieces[-1]=(pieces[-1][0],hi,u)
  else:pieces.append((low,hi,u))
 proof={'pieces':[[str(a),str(b),*[str(x) for x in u]] for a,b,u in pieces],'endpoints':[]}
 for r in sorted({v for a,b,u in pieces for v in (a,b)}):
  _,p=solve(r);proof['endpoints'].append([str(r),[[*t,str(x)] for t,x in p.items()]])
 (ROOT/'frontier6.json').write_text(json.dumps(proof,indent=2));return proof
def verify(pr):
 pieces=[(F(a),F(b),tuple(map(F,u))) for a,b,*u in pr['pieces']];ep={F(r):{tuple(t):F(x) for *t,x in v} for r,v in pr['endpoints']}
 assert pieces[0][0]==0 and pieces[-1][1]==F(20,49)
 for j,(r,s,u) in enumerate(pieces):
  assert r<s and all(x>=0 for x in u[:3]) and check(u) and (j==0 or r==pieces[j-1][1])
  for z in (r,s):
   p=ep[z];assert all(t in T and x>=0 for t,x in p.items()) and sum(p.values())==1
   for i,n in enumerate(SIZE):assert sum(t[i]*x for t,x in p.items())>=n*z
   assert sum(T[t]*x for t,x in p.items())==at(u,z)
  print(r,s,'price',*u,'frontier',*linear(u))
 for r,p in ep.items():print('break',r,'primal',p)
 print('PASS exact primal-dual covering frontier, verified all',len(T),'real maximal layer signatures')
if __name__=='__main__':
 T=classes(ROOT/'classes.txt')
 verify(discover() if '--discover' in sys.argv else json.loads((ROOT/'frontier6.json').read_text()))
