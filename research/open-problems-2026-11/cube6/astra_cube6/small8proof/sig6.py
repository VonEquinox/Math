from pathlib import Path
from itertools import combinations,combinations_with_replacement as cwr
from collections import Counter
import json,sys
K=int(sys.argv[1]);M=int(sys.argv[2]);D=60*M-147*K
V=[s for s in range(1,128) if s.bit_count()<=3]
def ht(d,c):
 S=[t for t in V if sum(v for j,v in enumerate(c) if t>>j&1)==d]
 return tuple(sum(s.bit_count()==j for s in S) for j in (1,2,3))
cs={}
for l in open('classes.txt'):
 d,wt,*v=map(int,l.split());s=ht(d,v);assert sum(x*y for x,y in zip(s,(10,2,1)))==wt
 if wt>=60-D:cs[s]=wt
cut=(2,10,20);assert cs[cut]==60
unit=sorted(c for c,w in cs.items() if w==60 and c!=cut);non=sorted(c for c,w in cs.items() if w<60)
types=unit+non
def ordinary(n,t,N):
 if len(n)==0:
  if not t: yield ()
  return
 if len(n)==1:yield (t,);return
 cc=n[0];sf=[max(x[j] for x in n[1:]) for j in range(3)]
 for q in range(t+1):
  if all(w<=q*x+(t-q)*y for w,x,y in zip(N,cc,sf)): 
   for u in ordinary(n[1:],t-q,[a-q*b for a,b in zip(N,cc)]):yield (q,)+u
def all_non():
 def inner(j,room,l):
  yield l
  for t in range(j,len(non)):
   cost=60-cs[non[t]]
   if cost<=room: yield from inner(t,room-cost,l+[t])
 return inner(0,D,[])
nonlists=list(all_non());ot={}
for E in range(1,min(21,M)+1):
 tar=[n*K-E*q for n,q in zip((7,21,35),cut)];qr=[]
 for nn in nonlists:
  h=M-E-len(nn)
  if h<0:continue
  r=[a-sum(non[i][j] for i in nn) for j,a in enumerate(tar)]
  for u in ordinary(unit,h,r):
   if any(sum(q*v[j] for q,v in zip(u,unit))<r[j] for j in range(3)):continue
   qs=list(u)+[nn.count(i) for i in range(len(non))];qr.append(qs)
 print('E',E,len(qr));ot[E]=qr
open(f'sig6-{K}.json','w').write(json.dumps({'types':types,'options':ot},separators=(',',':')))
