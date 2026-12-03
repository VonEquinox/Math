"""Independent exact checks for the last symbolic case. Pure Python; checks *ordinary*
cubic coefficients, not just values on the Boolean cube. No numerical optimizer."""
from itertools import product, combinations
from random import Random
from collections import Counter
from operator import xor
from functools import reduce
rng=Random(27613540)
def plus(*v):return [sum(x) for x in zip(*v)]
def sc(k,v):return [k*x for x in v]
def cube(f,g,h):return Counter_add((tuple(sorted((i,j,k))),a*b*c) for i,a in enumerate(f) for j,b in enumerate(g) for k,c in enumerate(h))
def physical(f,g):return Counter_add((tuple(sorted((i,j,j))),a*b) for i,a in enumerate(f) for j,b in enumerate(g))
def Counter_add(items):
 v=Counter()
 for k,a in items:v[k]+=a
 return v
def add(out,x,k=1):
 for m,v in x.items():out[m]+=k*v
for N in (3,4,5):
 for trial in range(50):
  row=lambda:[rng.randint(-9,9) for _ in range(N)]
  a,b,v,t,l,j,d= [row() for _ in range(7)]
  J=[row() for _ in range(4)]
  U=(a,plus(a,sc(2,v)),b,plus(a,b,sc(2,t)))
  E=[plus(h,sc(2,z)) for h,z in zip((j,sc(-1,plus(j,l)),sc(-1,l),l),J)]
  F=[plus(h,d) for h in E];p=plus(*E,sc(3,d))
  left=Counter()
  for u,e,f in zip(U,E,F):
   add(left,cube(f,u,e),2);add(left,cube(u,u,e),-1)
   add(left,physical(u,u),-2);add(left,physical(f,u),2);add(left,physical(u,f),2)
  assert all(not(t%2) for t in left.values())
  right=Counter()
  for x,y,z in ((a,a,plus(J[0],J[1],J[3])),(b,b,plus(J[2],J[3])),(l,a,b),
              (a,a,a),(a,a,b),(a,b,b),(plus(p,l),a,a),(plus(p,l),plus(p,l),a)):
   add(right,cube(x,y,z))
  assert all((left[m]//2-right[m])%2==0 for m in set(left)|set(right))
# Nonzero abstract values may be necessary but are not asserted realizable. Both separator
# polynomials are zero at EVERY eligible state and are 1 at all variable values zero.
for sa,sb in product(range(2),repeat=2):
 vals=[]
 for v in range(64):
  a,b,t,x,y,d=[v>>j&1 for j in range(6)]
  delta=sa*a^sb*b^d;c=a^b^t
  f=lambda a,b,t,x,y,d:0
  if sb:P=(1^a)*(1^b^t*d)
  else:
   U=(1^a)*(1^d^sa*t);V=(1^d^sa*a)*(a^t)
   P=(1^x)*(1^y)*U^(x*y*V)
   assert U^V==(1^d)*(1^t)^sa*(a^t)
  cap=sum((a,a^x,a^y,a^x^y))+(1+delta)*(b+c)
  if cap>=4:assert P==0
  vals.append(P)
 assert vals[0]==1
 for j in range(6):
  for v in range(64):
   if v>>j&1:vals[v]^=vals[v^(1<<j)]
 assert max(sum(w for j,w in enumerate((2,2,1,1,1,1)) if v>>j&1) for v,y in enumerate(vals) if y)<=4
print('PASS: 150 sets of full ordinary cubic coefficients; 256 Boolean states; check-matrix terminal proof is in text.')
