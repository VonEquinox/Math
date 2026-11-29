from itertools import combinations,combinations_with_replacement
from pathlib import Path
C=list(combinations(range(7),3));E=list(combinations(range(7),2));from collections import Counter
seen=Counter()
for v in combinations_with_replacement(range(7),5):
 b=[v.count(i)for i in range(7)];c=[1-z for z in b];K=tuple(sorted([u for u in b if u],reverse=True));h=int(K in[(3,1,1),(2,2,1)]);X={};seen[K]+=1
 for i,j in E:
  # coefficient of unary term mod 3 lifted by 1/2=2; quadratic cross coefficients in -z² are -2*c_i*c_j.
  x=(2*(2*c[i]-c[i]**2+2*c[j]-c[j]**2)-2*c[i]*c[j])
  if K==(5,):x-=2*((b[i]==5)+(b[j]==5))
  if K in((4,1),(3,2))and b[i]and b[j]:x-=1
  X[i,j]=x%3
 for U in C:
  zz=sum(c[i]for i in U);p=(zz==1)+h*all(b[i]>0 for i in U)
  assert (sum(X[e]for e in combinations(U,2))-p)%3==0
print('PASS all seven native unit types / 462 actual rows / 35 triple prices; no singleton, mark or cover assumption required',seen)
