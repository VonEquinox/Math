"""Exact modular/Hermite test data for the signed unit orbit lattice of Young subgroups on cuts."""
import sys,itertools
from math import lcm,comb,gcd,prod,factorial
from collections import Counter
from fractions import Fraction as F
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
def parts(k,maxv=999):
 if not k:yield ();return
 for i in range(min(k,maxv),0,-1):
  for r in parts(k-i,i):yield(i,)+r
def go(sizes):
 N=sum(sizes);nr=len(sizes);nz=N-2;types=[]
 for l in sizes:
  P=[[(0,)*l]]+[[tuple(a)+(0,)*(l-len(a))for a in parts(q)if len(a)<=l]for q in range(1,nz+1)]; types.append(P)
 pts=[s for s in itertools.product(*(range(a+1)for a in sizes))if sum(s) and s<=tuple(a-i for a,i in zip(sizes,s))];g=lambda s:gcd(*s);d=sum(F(1,i)for i in range(1,N)).denominator;D=lcm(d,*(g(s)*g(tuple(n-t for n,t in zip(sizes,s)))for s in pts))
 cols=[]
 def step(i,rem,V):
  if i<nr:
   for h in range(rem+1):
    for s in types[i][h]:step(i+1,rem-h,V+[s])
  elif rem==0:
   a=[tuple(1-b for b in l)for l in V];M=prod(factorial(n)//prod(factorial(t)for t in Counter(y).values())for n,y in zip(sizes,a));subs=[]
   for aa,n in zip(a,sizes):
    sub=[]
    for t in range(n+1):sub.append(Counter(sum(aa[j]for j in S)for S in itertools.combinations(range(n),t)))
    subs.append(sub)
   z=[]
   for p in pts:
    zz=Counter({0:1})
    for j,t in enumerate(p):
     n=Counter()
     for k,v in zz.items():
      for b,w in subs[j][t].items():n[b+k]+=w*v
     zz=n
    z.append(M*zz[1]//prod(comb(a,t)for a,t in zip(sizes,p)))
   cols.append(z)
 step(0,nz,[]);A=Matrix(cols).T;H=hermite_normal_form(A);Y=H.inv()*Matrix([1]*len(pts));true=lcm(*(int(x.q)for x in Y))
 print('young',sizes,'rows',len(pts),'types',len(cols),'D',D,'true',true,flush=True)
if __name__=='__main__':
 for n in map(int,sys.argv[1:]):
  for s in parts(n):
   if len(s)<=4:go(s)
