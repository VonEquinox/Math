"""All multiplicity vectors for 11 augmented labels in F2^3; only interchange B,C."""
from itertools import combinations
from functools import reduce
from operator import xor
def comps(n,k):
 if k==1:yield (n,);return
 for a in range(n+1):
  for b in comps(n-a,k-1):yield (a,)+b
norb=0
for c in comps(11,8):
 if reduce(xor,(j for j,m in enumerate(c) if m%2),0):continue
 if not any(a^b!=d for a,b,d in combinations([j for j in range(1,8) if c[j]],3)):continue
 if any(sum(c[j] for j in range(8) if j&r)<4 for r in (1,2,4)):continue
 if c>tuple(c[(j&1)|((j&2)<<1)|((j&4)>>1)] for j in range(8)):continue
 print(*c);norb+=1
assert norb==1196
