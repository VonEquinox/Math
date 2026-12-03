"""Recover two bad-row alternating forms from every admissible mod4 denominator assignment."""
from collections import Counter
from itertools import combinations,product
from eight_two_form_projection import D,N,app,basis,forms,red
O=D/'n8_two_forms';O.mkdir(exist_ok=True)
stats=Counter();cases=0
for m in range(120):
 FF,B=forms(m,True);OUT=[];profile=[]
 for ds in product((0,1),repeat=2):
  C=B.copy();ok=True
  for i in range(2):
   z=(1<<(224+i))|(ds[i]<<N);z=app(C,z)
   if z==1<<N:ok=False
  if not ok:continue
  v=[];ks=[]
  for n,L,E,ev in FF[11:]:
   p=[red(C,z)for z in ev];assert all(x in(0,1<<N)for x in p),(m,n,p)
   A=[0]*7
   for (i,j),w in zip(combinations(range(7),2),p):
    if w:A[i]|=1<<j;A[j]|=1<<i
   k=len(basis(A));ks.append(k);v+=E+A
  if min(ks)<2:continue
  profile.append((ds,ks));OUT.append([*ds,*ks,*v]);stats[tuple(sorted(ks))]+=1;cases+=1
 with(O/f'{m:03}.txt').open('w') as f:
  assert len(OUT)==1 and OUT[0][:2]==[1,1],(m,profile)
  print(len(OUT),file=f)
  for x in OUT:print(*x,file=f)
 print(m,profile)
assert stats=={(4,4):17,(4,6):30,(6,6):73}
print(stats,cases)
