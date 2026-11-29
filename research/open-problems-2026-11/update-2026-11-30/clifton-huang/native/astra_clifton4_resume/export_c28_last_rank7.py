"""Keep only conditions at which the external-C binary rank obstruction can fail."""
from collections import Counter
import sys
P,Q,C=15,63,0xc28
def span(A):
 V={0}
 for x in A:
  if x not in V:V|={x^v for v in V}
 return V
D=Counter()
for l in open(sys.argv[1]):
 i,m,e,k,*rows=map(int,l.split());assert e==6
 B,R=rows[:6],rows[6:];V=span([P,Q,*R])
 if C in V or any(b&P==P for b in B):continue
 U=V|{v^C for v in V};E=span(u for u in U if u.bit_count()==2)
 if C not in E:continue
 odd=[b for b in B if (b&C).bit_count()%2];assert len(odd)==2
 bs=odd[0]|odd[1]
 part=[];done=0
 for t in range(12):
  if done>>t&1:continue
  b=sum(1<<i for i in range(12)if i==t or (1<<t|1<<i)in E);part.append(b);done|=b
 assert bs in part
 if (C&bs).bit_count()!=2:continue
 cd=C&~bs
 if not any((b&cd)==cd and b!=bs for b in part):continue
 d=next(b for b in part if b&cd==cd)
 p=[m&P for m in part if m not in (bs,d)and (m&P).bit_count()==2]
 if len(p)!=1:continue
 D[len(part)]+=m
 print(i,m,e,k,*rows,p[0],cd)
print('candidate labels, n projected physical labels',dict(D),sum(D.values()),file=sys.stderr)
