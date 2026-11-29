from itertools import combinations
from fractions import Fraction as Q
from math import comb
from collections import Counter
for n in [6,7,8,9,10,11,12,13,14]:
 N=n+1;full=(1<<N)-1;J=([full^(1<<j)for j in range(2,N)]if n%2==0 else [full^(1<<i)^(1<<j)for i,j in combinations(range(N),2) if (i<2)==(j<2)])
 W=[sum((s&D).bit_count()%2 for D in J)for s in range(1<<n)];assert [i for i,z in enumerate(W)if not z]==[0,3] and sum(W)==(1<<(n-1))*len(J)
 if n==6:assert sorted(Counter(W).items())==[(0,2),(1,10),(2,20),(3,20),(4,10),(5,2)] and sum(sorted(W,reverse=True)[:15])==59
 if n==7:assert Counter(W)=={0:2,6:12,7:50,8:30,10:20,11:12,15:2} and sum(sorted(W,reverse=True)[:35])==370
for n in range(8,244,2):assert Q(comb(n,n//2-1),2**n)<=Q(7,32)
for n in range(6,244,2):assert Q(comb(n+2,n//2),2**(n+2))/Q(comb(n,n//2-1),2**n)==Q((n+2)*(n+1),n*(n+4))
print('PASS low-dimensional exact weights, floors/Cauchy base constants, even-dimension central-EKR ratio.')
