"""Exact checks for directed cycles, full rational LP feasible pairs, age bounds."""
from fractions import Fraction as F
from itertools import combinations_with_replacement,permutations
from random import Random
from math import factorial
from scipy.optimize import linprog
import numpy as np
R=Random(18727046);cert=0;cycles=0;roots=0;agebetter=0;lpbetter=0;best=None
def check(a,d,deep):
 global cert,cycles,roots,agebetter,lpbetter,best
 n=len(a);S=[0]
 for c in a:S+=[v+c for v in S]
 H=[s for s,v in enumerate(S) if s and v%d==0 and v<=d];N=factorial(n)
 W=sum(factorial(s.bit_count()-1)*factorial(n-s.bit_count()) for s,v in enumerate(S) if v==d);nw=F(n*W,N)
 A=np.array([[bool(s>>j&1) for j in range(n)] for s in H],int).reshape((-1,n));lo=linprog(np.ones(n),A_ub=-A,b_ub=-np.ones(len(H)),method='highs')
 assert lo.success
 xx=[F(float(v)).limit_denominator(10000) for v in lo.x];yy=[F(float(-v)).limit_denominator(10000) for v in lo.ineqlin.marginals]
 assert all(v>=0 for v in xx+yy) and all(sum(v for j,v in enumerate(xx) if s>>j&1)>=1 for s in H) and all(sum(v for v,s in zip(yy,H) if s>>j&1)<=1 for j in range(n)) and sum(xx)==sum(yy) and nw<=sum(xx)
 la=min(F(sum(d-(k*c)%d for c in a if c%d or c<=d),d) for k in range(d))
 t=sum(c%d!=0 for c in a);u=sum(c%d==0 and c>d for c in a);assert sum(xx)<=la<=F(2*n-t,2)-u
 agebetter+=la<F(2*n-t,2)-u;lpbetter+=sum(xx)<la;cert+=1
 if nw>0 and la>sum(xx) and (best is None or la-sum(xx)>best[0]):best=(la-sum(xx),a,d,nw,sum(xx),la,xx)
 if not deep:return
 for s,sv in enumerate(S):
  if sv!=d:continue
  X=[i for i in range(n) if s>>i&1]
  for b in permutations(X[1:]):
   C=(X[0],)+b;L=len(C);hh=[0]
   for j in C[:-1]:hh.append(hh[-1]+a[j])
   M={}
   for j,v in enumerate(hh):
    if (v%d) not in M or hh[M[v%d]]<v:M[v%d]=j
   E={v:hh[(j+1)%L]%d for v,j in M.items()};roots+=1
   for o in E:
    vv=o;path=[]
    while vv not in path:path.append(vv);vv=E[vv]
    cyc=path[path.index(vv):];indices=[C[M[z]] for z in cyc];value=sum(a[j] for j in indices);assert value%d==0 and value<=d;assert sum(xx[j] for j in indices)>=1;cycles+=1
for n in range(1,9):
 for i in range(45):
  d=R.choice([2,3,4,5,6,7,10]);a=tuple(R.randint(-2*d,3*d) for _ in range(n));check(a,d,n<=6)
for n in range(2,10):check((1,)*n,3,n<=7)
for a,d in [((3,-2,1,2,-1,4),1),((1,-1,4,4),4),((1,2,1,2,1,2),3),((2,3,-5,6,6,-1),6)]:check(a,d,True)
print('PASS primal/dual LP exact pairs',cert,'hit cycles',roots,'class-functional cycles checked',cycles,'age stricter than baseline',agebetter,'LP stricter than age',lpbetter)
print('Strict example (gap, numerators, denominator, n*w, LP, best age bound, feasible primal):',best)
