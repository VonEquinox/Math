"""Singleton-exact cuts; derive all nonnegative seven-type count vectors and certified cutoff."""
from itertools import product
from collections import Counter
S={h:set()for h in range(2,6)};last=[]
for a,b,c,d,e in product(range(6),range(8),range(8),range(12),range(12)):
 f=23-4*a-3*b-3*c-2*d-2*e;g=27-a-b-c-d-e-f
 if min(f,g)<0:continue
 for h in S:
  B=27-h-6*a-2*b-7*c-4*e;C=25-2*h-2*B
  if min(B,C)<0:continue
  S[h].add(g)
  if g==20:last.append((h,(a,b,c,d,e,f),B,C))
assert all(S[h]==set(range(8,21))for h in S)
assert all(row[1]in[(2,5,0,0,0,0),(3,3,0,1,0,0)]for row in last)
assert [(h,shape,B,C)for h,shape,B,C in last if B+(h%2==0)>=4]==[(2,(2,5,0,0,0,0),3,15)]
print('initial exact type-count range 8..20 at each h; g=20 cells',last,'parity permits only h=2 and shape (2,5,0,0,0,0).')
