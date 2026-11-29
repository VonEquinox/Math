from itertools import combinations_with_replacement
from collections import Counter
from math import comb
for n in range(3,10):
 N=n+1;nn=Counter();sh=set()
 for z in combinations_with_replacement(range(N),n-1):
  b=tuple(sorted((z.count(i)for i in range(N)),reverse=True));sh.add(b)
 for b in sh:
  c=tuple(1-x for x in b);p=c.count(1);z=c.count(0);l=sum(abs(v)==1 for v in c);W=sum(map(abs,c));assert W%2==0 and 1+W//2==p
  U=0
  for q in range(1<<n):
   A=[j for j in range(N)if q>>j&1];s=sum(c[j]for j in A);hit=lambda S:sum(c[j]for j in range(N)if S>>j&1)==1
   delta=sum(hit(q^(1<<j))-hit(1<<j)for j in range(N));h=(s==1);x=h and sum(x!=0 for x in c)==2
   if h:assert delta<=(n-6)+3*x;continue
   d=1-s;v=[-x if j in A else x for j,x in enumerate(c)];du=all(x%d==0 and x//d<=1 for x in v);assert sum(v)==2*d and (delta==0)==du and delta+2*int(not du)<=0;U+=du
  assert U==2**z*comb(l,p);nn[U]+=1
 print('PASS',n,'all q on all normalised shape representatives, histogram(number of unit anchors: number of row shapes)',dict(sorted(nn.items())))
