"""Native, standard-library enumeration of every legal unit column: independent of high-order solvers and labelled representatives."""
from itertools import combinations_with_replacement
from collections import Counter
C=Counter();m=Counter()
for z in combinations_with_replacement(range(7),5):
 c=tuple(1-z.count(i)for i in range(7));a=sum(c[:2]);h=a==1;cc=a==1 and sum(x!=0 for x in c)==2
 w=lambda v:(0,10,2,1)[min(v.bit_count(),7-v.bit_count())]
 mask=[int(sum(c[i]for i in range(6)if v>>i&1)==1)for v in range(64)]
 loss=60-sum(w(v^3)*b for v,b in enumerate(mask))
 g=sum(int(x==1-a)-int(x==1)for x in c[2:]);C[(h,loss,g)]+=1
 k='F'if cc else 'D'if not(h or loss)else'G'if h and g==0 else'Z'
 if k=='F':assert g==3
 elif k in('D','G'):assert g==0
 else:assert g<=-2
 m[k]+=1
assert m==dict(F=10,D=156,G=60,Z=236) and sum(C.values())==462
print('462 true rows, classes F,D,G,Z',dict(m),'negative gamma histogram',sorted((q,x)for q,x in C.items()if q[2]<0))
