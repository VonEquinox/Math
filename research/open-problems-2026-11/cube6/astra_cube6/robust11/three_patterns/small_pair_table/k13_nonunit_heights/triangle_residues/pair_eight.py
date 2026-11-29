from itertools import combinations,combinations_with_replacement
from collections import Counter
E=list(combinations(range(8),2));T=list(combinations(range(8),3));count=Counter()
for s in combinations_with_replacement(range(8),6):
 b=[s.count(i)for i in range(8)];c=[1-u for u in b];ty=tuple(sorted((a for a in b if a),reverse=True));ds={}
 for i,j in E:
  u,v=sorted([b[i],b[j]],reverse=True);star=0;pos=0;neg=0
  if ty in[(6,),(5,1),(4,2),(4,1,1),(3,2,1),(3,1,1,1)]:star=(b[i]==ty[0])+(b[j]==ty[0])
  if ty==(3,3):star=(b[i]==3)+(b[j]==3)
  if ty==(5,1):pos=int((u,v)==(5,1))
  if ty==(4,2):neg=int((u,v)==(4,2))
  if ty==(4,1,1):pos=int((u,v)==(4,1))
  if ty==(3,2,1):pos=int((u,v)==(3,1));neg=int((u,v)==(3,2))
  if ty==(3,1,1,1):pos=int((u,v)==(3,1))
  if ty in((2,2,2),(2,2,1,1)):pos=int((u,v)==(2,2))
  ds[i,j]=(star+pos-neg+(c[i]+c[j]==1)+(c[i]==1)+(c[j]==1))%3
 for q in T:
  ts=tuple(sorted((b[i]for i in q),reverse=True));g=int(ty==(4,1,1)and ts==(4,1,1))+2*int(ty==(3,2,1)and ts==(3,2,1))+int(ty==(3,1,1,1)and ts==(3,1,1))+int(ty==(2,2,1,1)and ts==(2,2,1))
  assert (sum(ds[e]for e in combinations(q,2))-g-(sum(c[i]for i in q)==1))%3==0,(ty,b,q)
 count[ty]+=1
assert sum(count.values())==1716;print('PASS all 1716 true unit rows x 56 true native triples on eight labels; physical pair/star and triangle corrections computed independently.',count)
