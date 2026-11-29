from itertools import combinations_with_replacement as cw
from collections import Counter
K=Counter();fr=Counter()
for z in cw(range(7),5):
 b=tuple(z.count(i)for i in range(7));c=tuple(1-x for x in b);shape=tuple(sorted((x for x in b if x),reverse=True));q=c[0]+c[1]==1
 hit=lambda s:int(sum(c[i]for i in range(7)if s>>i&1)==1)
 v=sum(hit(3|1<<j)-hit(1<<j)for j in range(2,7));assert v==sum((x==1-c[0]-c[1])-(x==1)for x in c[2:]);F=q and shape==(1,)*5
 assert v<=(3 if F else -4 if shape==(5,)else -3 if shape==(4,1)else 0)
 assert F==(v==3)
 if shape==(4,1):assert (v==-3)==(c[0]==c[1]==1)
 f=3*int(q)-v;assert f>=0;K[shape,v]+=1;fr[shape,f]+=1
assert sum(K.values())==462
print('PASS native 462; for all seven types the sharp best gamma and its multiplicity:')
for t in sorted(set(x[0]for x in K)):
 g=max(v for tt,v in K if tt==t);print(t,g,K[t,g])
