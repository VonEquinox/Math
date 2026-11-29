from itertools import combinations
from math import gcd,comb
from functools import reduce
def parts(n,u=0):
 if n==0:yield ();return
 for i in range(1,min(u or n,n)+1):
  for t in parts(n-i,i):yield(i,)+t
def direct(N,P):
 r=(N-1)//2;b=P+(0,)*(N-len(P));val=[0]*N
 for j in range(1,r+1):
  for S in combinations(range(N),j):
   if sum(b[i]for i in S)==j-1:
    for i in S:val[i]+=(-1)**(j-1)
 return val
import sys
for N in tuple(map(int,sys.argv[1:])) or (5,7,9,11,13,15,17):
 m=N-2;D=0;cc=0
 for P in parts(m):
  if len(P)==1:continue
  v=direct(N,P);D=reduce(gcd,(x-v[0]for x in v),D);cc+=1
 expected=reduce(gcd,(comb(m,j)for j in range(1,m)));assert D==expected
 print('PASS native odd-Smith generator',N,'labels',cc,'types, exact contrast gcd',D,flush=True)
