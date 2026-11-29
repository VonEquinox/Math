"""Exact arithmetic in Q; enumerate every multiplicity profile. No CAS or external library."""
from fractions import Fraction as F
from math import isqrt,prod
levels=set();num=0
def roots(A,B):
 assert A or B
 if not A:return []
 d=B*B-4*A*A
 if d<0 or isqrt(d)**2!=d:return []
 return {F(-B+s*isqrt(d),2*A)for s in[-1,1]}
for m in range(1,9):
 for p in range(9-m):
  q=8-m-p
  if p<q or not p+q:continue
  a,b,c=m-1,p-1,q-1;num+=1
  X=roots(a*c+3*b,a*a+c*c-b*b-9);Y=roots(a*b+3*c,a*a+b*b-c*c-9)
  for x in X:
   for y in Y:
    t=x*y
    if t==0 or a*t+b*x+c*y!=3 or a/t+b/x+c/y!=3 or x**(a+b)*y**(a+c)!=-1:continue
    ts=[t]*m+[x]*p+[y]*q;assert prod(ts)==-t*t;levels.add(tuple(sorted(ts)))
assert levels=={(-1,-1,-1,1,1,1,1,1)}
print('PASS all',num,'rational multiplicity profiles for potentially degenerate outer row; sole eight levels',levels)
