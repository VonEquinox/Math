"""Labelled extremal counts for a fixed named parity cut. Direct integer recurrences (exponential formula, no floating arithmetic)."""
from functools import cache
from math import comb
@cache
def zero(s,t):
 if s==0:return 1
 if s>t:return 0
 ans=0
 for k in range(1,s+1):
  for b in (k,k+1):
   if b<=t:ans+=comb(s-1,k-1)*comb(t,b)*zero(s-k,t-b)
 return ans
@cache
def pure(n): # at most one odd block, exactly n mod 2
 if n==0:return 1
 z=0
 for k in range(1,n//2+1):
  u=2*k;z+=comb(n-1,u-1)*(comb(u,k)//2)*pure(n-u)
 if n%2:
  for k in range((n-1)//2+1):
   u=2*k+1;z+=comb(n-1,u-1)*comb(u,k)*pure(n-u)
 return z
@cache
def marked(t):
 if t==0:return 1
 z=0
 for u in range(1,t+1):z+=comb(t-1,u-1)*comb(u,u//2)*marked(t-u)
 return z
def balanced(s):return 1 if s<2 else comb(s,s//2)//(1+(s%2==0))
def counts(s,t):
 s,t=sorted((s,t));return (zero(s,t),pure(t) if s==0 else marked(t) if s==1 else 1,balanced(s)*balanced(t))
if __name__=='__main__':
 from verify_prescribed_parity import models
 for N in range(5,11):
  for s in range(N//2+1):
   t=N-s;z=counts(s,t)
   if N in (5,6,7):assert tuple(len(models(N,r,s))for r in range(3))==z
   print(N,s,t,*z)
 print('PASS integer recurrences match actual labelled block vectors for all N=5,6,7')
