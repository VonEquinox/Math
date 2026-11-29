"""Enumerate all raw S5 monomial orbits and the exact necessary lower-dimensional support cuts."""
import itertools,sys
from itertools import combinations
def partitions(n,N,lo=0):
 if N==1:
  if n>=lo:yield (n,)
  return
 for j in range(lo,n//N+1):
  for u in partitions(n-j,N-1,j):yield (j,)+u
def ok(u,r):
 s=sum(j%2 for j in u)
 for l,C in [(2,1),(3,3),(4,9)]:
  v=sorted(x+C*(x%2) for x in u)
  if sum(v[:l])<C*(r+s):return False
 return True
if __name__=='__main__':
 k,D=map(int,sys.argv[1:]);n=[0]*6;a=n.copy()
 for u in partitions(D,5):
  t=sum(v%2 for v in u);n[t]+=1
  if ok(u,2*k-D):a[t]+=1
 print('D,k',D,k,'raw parities totals',n,'survivors',a)
