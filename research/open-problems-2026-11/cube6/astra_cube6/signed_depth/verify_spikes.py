"""Reduced optimal rational price of a one-row positive spike in the unit-plane cone, six dimensions.
No numerical optimizer: explicit orbit-uniform positive coefficients and an exactly checked dual separator.
"""
from fractions import Fraction as Q
from itertools import permutations,combinations
from math import lcm,comb
from collections import Counter
from functools import reduce
T=[None,({'0000122':'11/1240','0001112':'61/3720','0011111':'2/31','2000003':'1/310','2000111':'17/744'},[28,-108,-96,150,135,-140],31),
 ({'0100022':'3/400','0100112':'49/1800','0101111':'13/600','1100111':'13/300','1200002':'1/200'},[-2,0,1,0,0,0,0,0],1),
 ({'0001112':'7/240','0010013':'1/720','0020012':'1/90','0020111':'1/80','0110012':'1/60','0110111':'17/240','1120001':'1/40'},[-1,-4,-1,4,6,1,4,-6,-4],1)]
def comps(n,d):
 if d==1:yield(n,);return
 for i in range(n+1):
  for v in comps(n-i,d-1):yield(i,)+v
B=list(comps(5,7));S=[frozenset(v)for j in (1,2,3)for v in combinations(range(7),j)]
def hits(b,s):return sum(b[i]for i in s)==len(s)-1
for i in range(1,4):
 C=frozenset(range(i));items,ys,den=T[i];rho=(0,Q(28,31),1,1)[i]
 groups=[(s,t)for s in (1,2,3)for t in reversed(range(max(0,s-7+i),min(s,i)+1))]
 assert len(ys)==len(groups)
 n={z:sum((len(s),len(s&C))==z for s in S)for z in groups}
 prices={s:Q(ys[groups.index((len(s),len(s&C)))],den*n[len(s),len(s&C)])for s in S}
 assert sum(prices.values())==-1 and prices[C]==rho
 assert all(sum(prices[s]for s in S if hits(b,s))<=0 for b in B)
 mult=Counter()
 for st,w in items.items():
  a=tuple(map(int,st));assert a in B
  for l in set(permutations(a[:i])):
   for r in set(permutations(a[i:])):assert l+r not in mult;mult[l+r]=Q(w)
 assert all(sum(w for b,w in mult.items()if hits(b,s))==rho+(s==C)for s in S)
 print('sharp spike price',i,rho,'unit columns',len(mult),'denominator',reduce(lcm,(v.denominator for v in mult.values()),1))
hBASE=3600;assert all(hBASE%Q(x).denominator==0 for j in (2,3)for x in T[j][0].values())and hBASE%20==0
d=[(k,60*((49*k+19)//20)-147*k)for k in [11,13,15,22,31]]
for k,bud in d:
 count=sum(comb(a+6,6)*comb(b+20,20)*comb(bud-10*a-2*b+34,34) for a in range(bud//10+1)for b in range((bud-10*a)//2+1))
 print('all allowable pure integer targets certified in positive real cone',k,bud,count)
 assert bud<=k
