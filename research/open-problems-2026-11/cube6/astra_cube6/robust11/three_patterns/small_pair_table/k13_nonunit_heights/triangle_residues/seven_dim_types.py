from itertools import combinations,combinations_with_replacement
from collections import Counter
E=list(combinations(range(8),2));T=list(combinations(range(8),3));cnt=Counter()
for s in combinations_with_replacement(range(8),6):
 b=[s.count(j)for j in range(8)];c=[1-z for z in b];typ=tuple(sorted((z for z in b if z),reverse=True));X={};cnt[typ]+=1
 for i,j in E:
  a=2*(2*c[i]-c[i]**2+2*c[j]-c[j]**2)-2*c[i]*c[j]
  # subtract easy (degree <=2) part of physical ghost to leave corrected signal in true edge span
  if typ==(5,1):a-=2*((b[i]==5)+(b[j]==5))-(b[i]*b[j]==5)
  if typ==(4,1,1):a-=(b[i]*b[j]==4)
  if typ==(3,2,1):a-=(sorted([b[i],b[j]])==[2,3])
  X[i,j]=a%3
 for u in T:
  Z=tuple(sorted((b[i]for i in u),reverse=True));g=0
  if typ==(4,1,1) and Z==(4,1,1):g=1
  if typ==(3,2,1) and Z==(3,2,1):g=2
  if typ==(3,1,1,1) and Z==(3,1,1):g=1
  if typ==(2,2,1,1) and Z==(2,2,1):g=1
  assert (sum(X[e]for e in combinations(u,2))-(sum(c[i]for i in u)==1)-g)%3==0,(typ,b,u)
print('PASS',sum(cnt.values()),'actual eight-label unit rows, each on all 56 native triples; only 411/321/3111/2211 corrective prices 1/2/3/2. Counts:',cnt)
