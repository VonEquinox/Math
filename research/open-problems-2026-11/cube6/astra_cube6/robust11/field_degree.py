from itertools import combinations,product
from collections import defaultdict,Counter
by=defaultdict(Counter);mult=Counter()
for b in product(range(6),repeat=7):
 if sum(b)!=5:continue
 tp=tuple(sorted((i for i in b if i),reverse=True));mult[tp]+=1;c=[1-v for v in b];hits=[s for s in range(128)if s.bit_count()<=3 and sum(c[i]for i in range(7)if s>>i&1)==1]
 coeff=[(q.bit_count(),sum(1-2*((s&q).bit_count()%2)for s in hits))for q in range(128)if q.bit_count()%2==0]
 for p in (3,5,7):
  d=max(k for k,a in coeff if a%p);by[tp][p,d]+=1
for tp in sorted(by,reverse=True):print(tp,mult[tp],[(p,next(d for k,d in by[tp]if k==p))for p in(3,5,7)])
assert sum(mult.values())==462
for label,p,d,n in [('graph cuts F3',3,2,161),('order at most four F5',5,4,455)]:
 a=sum(v for c in by.values()for (k,s),v in c.items()if k==p and s<=d);assert a==n;print(label,a,'of 462')
