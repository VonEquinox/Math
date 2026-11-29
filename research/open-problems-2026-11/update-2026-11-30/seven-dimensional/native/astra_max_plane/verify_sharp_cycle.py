"""Independent exact subset / rotation / equality / mixed-q checks. stdlib only."""
from fractions import Fraction as F
from itertools import combinations_with_replacement,permutations,combinations
from math import factorial
from random import Random
from collections import Counter
r=Random(4126297)
def hits(a,d):
 n=len(a);vals=[0]
 for x in a:vals += [z+x for z in vals]
 wt=sum(factorial(s.bit_count()-1)*factorial(n-s.bit_count()) for s,v in enumerate(vals) if s and v==d)
 return vals,wt
def eq(a,d):
 n=len(a);fr=[v for v in a if v%d];t=len(fr)
 if t==0:return max(a)<=d and sum(a)>=d
 if t<n:return t==2 and sum(fr)==(3-n)*d and all(v==d for v in a if not v%d)
 if n==1:return False
 if n==2:return sum(a)==d
 return all((d-2*v)%(2*d)==0 and d>=2*v for v in a) and sum((d-2*v)//(2*d) for v in a)<=n//2-1
cnt=ne=0;totalcir=perms=certs=0
def chk(a,d,deep=False):
 global cnt,ne,totalcir,perms,certs
 n=len(a);V,W=hits(a,d);t=sum(x%d!=0 for x in a);cap=(2*n-t)*factorial(n-1);assert 2*W<=cap and ((2*W==cap)==eq(a,d)),(a,d,2*W,cap,eq(a,d));cnt+=1;ne+=2*W==cap
 if not deep:return
 goods={};nobj=0
 for s,v in enumerate(V):
  if not s or v!=d:continue
  S=tuple(i for i in range(n) if s>>i&1);C=tuple(i for i in range(n) if not s>>i&1)
  for rr in permutations(S[1:]):
   circ=(S[0],)+rr;k=len(circ);H=[0]
   for i in circ[:-1]:H.append(H[-1]+a[i])
   for tail in permutations(C):
    totalcir+=1;nobj+=1;ns=0;fs=0
    for j in range(k):
     word=circ[j:]+circ[:j]+tail;z=0;out=None
     for h,i in enumerate(word):
      z+=a[i]
      if z>0 and z%d==0:out=(h+1,z);break
     good=out==(k,d)
     others=[i for i in range(k) if (H[i]-H[j])%d==0]
     expect=j==min(i for i in others if H[i]==max(H[l] for l in others))
     assert good==expect
     if good:
      assert word not in goods;goods[word]=k;ns+=1;fs+=1 if a[word[0]]%d else 2
    assert ns==len(set(x%d for x in H)) and fs>=2
 assert nobj==W
 for p in permutations(range(n)):
  perms+=1;z=0;first=None
  for j in range(n):
   z+=a[p[j]]
   if z>0 and z%d==0:first=(j+1,z);break
  assert (first is not None and first[1]==d)==(p in goods)
  if p in goods:assert goods[p]==first[0]
 rates=[1]*n
 for e in range(2,d+1):
  if d%e:continue
  out=[i for i,x in enumerate(a) if x%e]
  q=min((m.bit_count() for m in range(1,1<<len(out)) if sum(a[j] for k,j in enumerate(out) if m>>k&1)%e==0),default=n+1)
  if not out:continue
  for i in out:rates[i]=max(rates[i],q)
  certs+=1;assert W<=factorial(n-1)*(n-len(out)+F(len(out),q))
 assert W<=factorial(n-1)*sum(F(1,h) for h in rates)
for d in [2,3,4,5,6]:
 for n in range(1,7):
  A=sorted(set([-2*d,-d,0,d,2*d,-1,1,d-1,d+1,2,d//2]))
  for a in combinations_with_replacement(A,n):chk(a,d)
for a,d in [((1,1,1,1,1,1),2),((-1,1,1,1,1,1),2),((2,2,2,-1,1,2),2),((1,-1,4,4),4),((2,2,3,3),6),((1,5,-5,6,6,-7,0),6)]:chk(a,d,True)
for n in range(1,8):
 for _ in range(38):
  d=r.choice([2,3,4,5,6,10,12,15]);a=tuple(r.randint(-d,2*d) for i in range(n));chk(a,d,True)
print('PASS exact normals',cnt,'equality',ne,'disjoint cycle-tail objects',totalcir,'entire permutations',perms,'subgroup certificates',certs)
