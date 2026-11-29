"""Burnside census of raw count-admissible complete marked HIGH multisets, before Walsh/odd-support filters."""
from orbit_excess import *
from fractions import Fraction
from functools import lru_cache
ct=[tuple(sum(v.bit_count()==k and hit(a,v)for v in V)for k in (1,2,3))for a in A]
perms=list(itertools.permutations(range(7)));types=collections.defaultdict(lambda:[None,0]);Fix={}
for p in perms:
 s=set();cy=[]
 for i in range(7):
  if i in s:continue
  j=i;L=0
  while j not in s:s.add(j);L+=1;j=p[j]
  cy.append(L)
 k=tuple(sorted(cy));types[k][0]=p;types[k][1]+=1
for k,(p,m)in types.items():
 for i in range(11):
  if i==5:continue
  st=set(per[i]);cc=[]
  while st:
   a=next(iter(st));n=0
   while a in st:st.remove(a);n+=1;a=tuple(a[p[j]]for j in range(7))
   cc.append(n)
  d=[1]+[0]*21
  for a in cc:
   for j in range(a,len(d)):d[j]+=d[j-a]
  Fix[k,i]=d
@lru_cache(None)
def burn(q):return sum(m*math.prod(Fix[k,i][u]for i,u in enumerate(q)if i!=5 and u) for k,(_,m)in types.items())//5040
def run(p):
 tb=[]
 for sp in [-1,*range(6,11)]:
  n=25-p-(sp>=0)
  for cut in itertools.combinations(range(n+5),5):
   z=(-1,)+cut+(n+5,);qs=tuple(z[i+1]-z[i]-1 for i in range(6))+tuple(int(i==sp)for i in range(6,11))
   s,b,t=[sum(f*cc[k]for f,cc in zip(qs,ct))+p*ct[11][k]-10*sum(v.bit_count()==k+1 for v in V)for k in range(3)]
   if not(0<=s<=(sp<0)and b>=0 and t>=5):continue
   tb.append((burn(qs),qs,s,b,t))
 print('p',p,'layer-count profiles',len(tb),'whole unordered raw high multisets',sum(z[0]for z in tb),'top',[(a,b[0:5]+b[6:])for a,b,*_ in sorted(tb,reverse=True)[:5]],flush=True)
for pp in (8,9,10,11):run(pp)
