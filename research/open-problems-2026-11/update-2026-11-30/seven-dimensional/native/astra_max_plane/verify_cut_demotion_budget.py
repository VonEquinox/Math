"""Independent exhaustive small flow validation of the all-J Hall formula against literal assignments of per-point survival credits."""
from itertools import combinations,product
from functools import lru_cache
from random import Random
import sys
def hall(groups,exc,cap):
 n=len(cap)
 for J in range(1<<n):
  if sum(max(0,(j&J).bit_count()-e)for j,e in zip(groups,exc))>sum(c for i,c in enumerate(cap)if(J>>i)&1):return False
 return True
def brute(groups,exc,cap):
 xs=[]
 for I,e in zip(groups,exc):
  ix=[j for j in range(len(cap))if I>>j&1];b=max(0,len(ix)-e);xs.append(list(combinations(ix,b)))
 xs.sort(key=len)
 @lru_cache(None)
 def rec(a,c):
  if a==len(xs):return True
  for s in xs[a]:
   if all(c[i]>0 for i in s):
    d=list(c)
    for i in s:d[i]-=1
    if rec(a+1,tuple(d)):return True
  return False
 return rec(0,tuple(cap))
def main():
 z=Random(613);yes=no=0
 for n in range(1,7):
  for u in range(1500):
   q=z.randrange(0,13);G=[z.randrange(1<<n)for _ in range(q)];e=[z.randrange(n+1)for _ in G];c=[z.randrange(5)for _ in range(n)];w=hall(G,e,c);assert w==brute(G,e,c);yes+=w;no+=not w
 print('PASS joint cut-demotion Hall capacity:',yes,'feasible,',no,'infeasible direct small assignments')
if __name__=='__main__':main()
