"""Independently obtain every outer tuple by seven ordinary layer totals. No high-frame combinatorial recurrence is reused."""
from pathlib import Path
from itertools import combinations_with_replacement as cw
from collections import Counter
import json,sys
p=Path(__file__).resolve().parent;k,r=map(int,sys.argv[1:]);R=60*r-145*k;assert R==10;X=p/f'k{k}m{r}';Z=json.loads((X/'jobs.json').read_text());sh={}
for z in cw(range(7),5):
 b=tuple(z.count(i)for i in range(7));shape=tuple(sorted(filter(bool,b),reverse=True));c=tuple(1-a for a in b)
 if shape in sh:continue
 Q=[s for s in range(128)if 1<=s.bit_count()<=3 and sum(c[i]for i in range(7)if s>>i&1)==1];sh[shape]=tuple(sum(s.bit_count()==j for s in Q)for j in(1,2,3))
W=[sh[a]for a in sorted(sh,reverse=True)];cols=[tuple(v[j]for v in W)for j in range(3)];sig=set();count=0
def enum(i,x,rem,s,p0,t0):
 global count
 if i==7:
  assert not rem;A=s-7*k;T=t0-35*k
  if A<0 or T<0:return
  for h in range(6):
   P=p0-20*k-h
   if P<0 or 10*A+2*P+T+2*h!=R:continue
   marks=['none']if not A else['0','2'];a,b,c,_,e,_,_=x
   for m in marks:
    if 4*a+3*b<=3*h+int(m=='2'):sig.add((f'cfg-h{h}-{m}.dat',a,b,c,e,P,T,h))
  return
 for z in ([rem]if i==6 else range(rem+1)):enum(i+1,x+(z,),rem-z,s+z*W[i][0],p0+z*W[i][1],t0+z*W[i][2])
enum(0,(),r,0,0,0);assert {tuple(z[:8])for z in Z}==sig
D=[0]*7
for i,z in enumerate(Z):
 pp=X/f'{i}.log'
 if not pp.exists():continue
 a=pp.read_text().splitlines();header=list(map(int,a[0].split()));_,h,n,e,b,c,total,count=header
 assert (z[7],sum(z[1:4]),z[4],z[5],z[6])==(h,n,e,b,c)
 w=a[1].split();assert w[:7]==['COMPLETE',str(h),'range','0',str(count),'labels',str(total)]and w[-3:]==['native','systems','zero']
 e=[1,count]+[int(w[w.index(v)+1])for v in ['labels','marks','upper','terminal','nodes']];D=[x+y for x,y in zip(D,e)]
print('PASS aggregate shapes native layers',W,'complete outer tuples',len(sig),'of which fully closed/ranges/labels/marked/full221/nonnegativeFull4/lowNodes',D,flush=True)
