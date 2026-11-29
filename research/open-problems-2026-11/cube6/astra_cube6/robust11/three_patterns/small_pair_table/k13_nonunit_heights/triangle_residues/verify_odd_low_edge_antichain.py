from itertools import combinations
from collections import Counter
for N in (5,7):
 V=range(N);m=N//2;E=list(combinations(V,2));n=len(E);good=set();pairs=[];feas_part={}
 for k in range(m+1):
  for a in combinations(V,k):
   A=set(a);R={e for e in E if len(set(e)&A)!=1};cost=[sum(not set(f).isdisjoint(e)for f in R)for e in E]
   if max(cost)>N-2:continue
   mask=sum((v<=N-4)<<i for i,v in enumerate(cost));s=mask
   while True:
    good.add(s);feas_part[s]=a
    if not s:break
    s=(s-1)&mask
 ec=[(1<<i)|(1<<j)for i,j in E];sups=[0]*(1<<n);holes=Counter()
 for mask in range(1<<n):
  p=mask&-mask
  if p:sups[mask]=sups[mask^p]|ec[p.bit_length()-1]
  nv=sups[mask].bit_count();assert (nv<=m)==(mask in good)
  if nv>m:
   mm=mask
   while mm:
    p=mm&-mm;mm^=p
    if sups[mask^p].bit_count()>m:break
   else:holes[nv,mask.bit_count()]+=1
 if N==7:assert len(good)==162 and holes=={(4,2):105,(4,3):140}
 print('PASS direct clique pair prices, every low-price subset checked',N,1<<n,'feasible',len(good),'minimal conflicts (points,edges)',sorted(holes.items()))
