from itertools import product
from fractions import Fraction as Q
from math import comb
from random import Random
from linear_threshold_decider import decide
def enc(v,cs):
 k=len(cs);a=[]
 for j in range(1,v+1):
  for truth in (0,1):
   a.append(10**(j-1)+sum(10**(v+k+s)*sum(1 for lit in C if abs(lit)==j and (lit>0)==truth) for s,C in enumerate(cs)))
 for s in range(k):
  for t in (1,2,3):a.append(10**(v+s)+t*10**(v+k+s))
 T=sum(10**i for i in range(v+k))+4*sum(10**i for i in range(v+k,v+2*k))
 return a,T
rs=Random(62109840);counts=checks=0
for v in (2,3,4):
 for k in (1,2,3):
  for z in range(4):
   cs=[[rs.choice([-1,1])*rs.randint(1,v) for j in range(rs.randint(1,3))] for s in range(k)]
   sat=sum(all(any(bool(bits[abs(x)-1])==(x>0) for x in C) for C in cs) for bits in product((0,1),repeat=v))
   a,T=enc(v,cs);m=len(a);p=2;n=m+p;ll=v+k;count=0
   vals=[0]*(1<<len(a))
   for i in range(1,len(vals)):
    f=i&-i;vals[i]=vals[i^f]+a[f.bit_length()-1]
    if vals[i]==T:assert i.bit_count()==ll;count+=1
   assert count==sat;counts+=1
   c=[Q(x,T) for x in a]+[Q(1)]*p
   for K in sorted({1,sat,sat+1}):
    R=Q(m)-Q(K,comb(n-1,ll-1));zz=decide(c,R)
    assert zz['near']==(sat>=K)
    if 'scaled_deficit' in zz:assert Q(zz['scaled_deficit'])==m-Q(sat,comb(n-1,ll-1))
    checks+=1
print(counts,'CNFs checked by assignment and original labelled subset masks;',checks,'exact rational threshold decisions checked')
