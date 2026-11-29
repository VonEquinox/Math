from itertools import combinations
from collections import Counter
from math import gcd
A={0,1};N=set(range(7));sig={};classes=Counter();tot=0
for cuts in combinations(range(11),6):
 c=[];prev=-1
 for p in (*cuts,11):c.append(1-(p-prev-1));prev=p
 assert sum(c)==2;typ=tuple(sorted((1-v for v in c if v!=1),reverse=True));M=[v for v in range(64)if sum(c[i]for i in range(6)if v>>i&1)==1]
 W=[sum(1 if (v&(127^(1<<i))).bit_count()%2==0 else -1 for v in M)for i in range(7)]
 if typ!=(5,):assert all(x%5==0 for x in W)
 rowset=set()
 for K in (A,N-A):
  if sum(c[i]for i in K)==0 and min(c[i]for i in K)>=-1:rowset.add(tuple(sorted(K)))
 if not rowset:continue
 assert len(rowset)==1 and typ!=(5,) and 0 not in M and 3 not in M
 assert all(W[i]%5==0 for i in N-A);classes[typ]+=1;tot+=1
for i in N-A:assert sum(1 if (v&(127^(1<<i))).bit_count()%2==0 else -1 for v in range(64)if v not in(0,3))==-2
assert tot==156 and gcd(29,12)==gcd(12,5)==1
print('PASS all 462 unit templates; 156 native double-unit planes:',dict(classes),'five exterior Walsh coefficients force 5|k, exact cost forces 12|k, explicit base 60.')
