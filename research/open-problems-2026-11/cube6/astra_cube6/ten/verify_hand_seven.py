"""No orbit candidates or saved proof log: only 11 types, coefficient seed incidence, and 10 four-set counts."""
from itertools import combinations
from collections import Counter
A=[(-4,1,1,1,1,1,1),(-3,0,1,1,1,1,1),(-2,-1,1,1,1,1,1),(-2,0,0,1,1,1,1),(-1,-1,0,1,1,1,1),(-1,0,0,0,1,1,1),(-3,-1,1,1,1,1,2),(-2,-2,1,1,1,1,2),(-3,-2,1,1,1,1,3),(-2,-1,0,1,1,1,2),(-1,-1,-1,1,1,1,2),(0,0,0,0,0,1,1)]
V=[v for v in range(1,128)if v.bit_count()<=3];hits=lambda a:[v for v in V if sum(a[i]for i in range(7)if v>>i&1)==1]
C=[tuple(sum(v.bit_count()==u for v in hits(a))for u in (1,2,3))for a in A];out=[]
for sp in[-1,6,7,8,9,10]:
 n=18-(sp>=0)
 for sep in combinations(range(n+5),5):
  f=(-1,)+sep+(n+5,);q=[f[i+1]-f[i]-1 for i in range(6)]+[int(sp==i) for i in range(6,11)]+[7]
  s,b,t=[sum(j[k]*z for j,z in zip(C,q))-v for k,v in enumerate((70,210,350))]
  if 0<=s<=(sp<0) and b>=0 and t>=5:out.append((q,s,b,t))
assert [(q[4:6],s,b,t)for q,s,b,t in out]==[([2,16],0,12,6),([3,15],1,7,6)]
for j in (4,5,11):
 for Q in (q for q in range(128)if q.bit_count()in(4,6)):
  v=sum((-1)**((s&Q).bit_count())for s in hits(A[j]))
  if j==4:assert v==(0 if Q&4 else -20) if Q.bit_count()==6 else (v==0 if Q&4 else abs(v)==4)
  elif j==5:assert v==(-24 if Q==sum(1<<i for i,z in enumerate(A[j])if z)else 0)
  else:assert v==0
cs=3;q4=[q for q in range(128)if q.bit_count()==4 and q&cs==cs]
assert len(q4)==10 and sum(q.bit_count()==4 and (q&cs).bit_count()==1 for q in range(128))==20
for v in V:
 if v.bit_count()<2:continue
 h=sum((v&q).bit_count()%2 for q in q4)
 assert h==((0 if v==cs else 6) if v.bit_count()==2 else (6 if not(v&cs)else 4))
assert 4*5>1+3*6 and 18-4<16
assert all(h>=10 for h in range(13)for c in range(7)if 3*h-c==28)
assert 20>16
print('PASS 18 noncut type count => two possibilities; all 42 true fourth/sixth signs; all 56 pair/triple parity prices; 19<20, 16<20.')
hh=hits(A[3]);fc={q:sum((-1)**((s&q).bit_count())for s in hh)for q in range(128)if q.bit_count()in(4,6)}
assert Counter(v for v in fc.values()if v)=={-16:1,-8:4}
for i,j in combinations(range(7),2):
 c=(1<<i)|(1<<j);g=[q for q in fc if q.bit_count()==4 and q&c==c]
 assert sum(-fc[q]//2 for q in g)in (0,12,16)
assert 96-6*6>56 and 20-5>14
print('PASS two eight-cut profiles and joint price sum 0/12/16 for all 21 candidate center pairs.')
