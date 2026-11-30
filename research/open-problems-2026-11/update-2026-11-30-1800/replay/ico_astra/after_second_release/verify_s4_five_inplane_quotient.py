"""Exact rank-two positive-circuit census for 6 nonzero quotient slots.
Every oriented ray represented ±(1,a), ordered slope. No metric assumptions."""
from itertools import combinations,product
from collections import Counter,defaultdict
from math import prod

def words(n):
 if n==0:yield ()
 else:
  for a in (1,2):
   if a>n:continue
   for s in range(a+1):
    for z in words(n-a):yield ((s,a-s),)+z
def sign_count(A,i):
 # orientation det((1,i),(1,j)): positive on higher slopes.
 return sum(p if j>i else n for j,(p,n) in enumerate(A)if j!=i),sum(n if j>i else p for j,(p,n) in enumerate(A)if j!=i)
def circuits(A):
 pair=sum(p*n for p,n in A)
 three=0
 for i,j,k in combinations(range(len(A)),3):
  p0,n0=A[i];p1,n1=A[j];p2,n2=A[k]
  three+=p0*n1*p2+n0*p1*n2
 return pair,three
C=defaultdict(Counter);Z=Counter()
A0=tuple(a for a in words(6)if all(min(sign_count(a,i))>=2 for i in range(len(a))))
for a in A0:
 k=tuple(sorted(sum(z)for z in a));p,c=circuits(a)
 C[k][p,c]+=1
 if p+c>=7:Z[k,p,c]+=1
print("full six quotient profiles side-safe",len(A0))
for k in sorted(C):print(k,dict(sorted(C[k].items())))
print("after necessary positive circuit count ≥7",sum(Z.values()))
print(dict(sorted(Z.items())))
assert len(A0)==83 and sum(Z.values())==74 and all(c==8-2*p for a in A0 for p,c in [circuits(a)])
