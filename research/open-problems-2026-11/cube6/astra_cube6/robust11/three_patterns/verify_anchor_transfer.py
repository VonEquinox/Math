from itertools import combinations_with_replacement as cw
from collections import Counter
for n in range(3,10):
 ct=Counter()
 for z in cw(range(n+1),n-1):
  c=tuple(1-z.count(i)for i in range(n+1));s=c[0]+c[1];ga=sum((s+c[j]==1)-(c[j]==1)for j in range(2,n+1));h=s==1
  if h:
   x=sum(i!=0 for i in c)==2;assert ga<=(n-6)+3*x
  else:
   d=1-s
   # Use the seven-label total-2 normalization after flipping both A signs: sum changes from 2 to 2(1-s). No extra offset is required.
   co=tuple(-v if i<2 else v for i,v in enumerate(c));db=all(v%d==0 and v//d<=1 for v in co);assert sum(co)==2*d and (ga==0)==db and ga<=(-2 if not db else 0)
   ct['double'if db else'bad']+=1
 print('PASS n',n,dict(ct))
