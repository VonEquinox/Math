"""Genuine rank seven only. Singleton blocks in W+<C> force four outside-low true coefficients zero when C is external."""
from collections import Counter
from struct import unpack
import gzip,sys
P,Q=15,63;C=int(sys.argv[2],16)if len(sys.argv)>2 else 0x82c
def span(S):
 V={0}
 for x in S:
  if x not in V:V|={y^x for y in V}
 return V
D=Counter()
with gzip.open(sys.argv[1],'rb')as f:
 N,=unpack('<i',f.read(4))
 for idx in range(N):
  mu,n=unpack('<ii',f.read(8));S=unpack('<'+'H'*n,f.read(2*n));V=span((P,Q,*S))
  if len(V)!=128:continue
  if C in V:continue
  E=span(r for r in V if r.bit_count()==2);e=len(E).bit_length()-1
  if P not in E or e not in (5,6):continue
  W=V|{v^C for v in V};ne=span(r for r in W if r.bit_count()==2)
  if C not in ne:continue
  B=0
  for v in ne:
   if v.bit_count()==2:B|=v
  t=12-B.bit_count()
  D[e,t]+=mu
print('graph rank, remaining true singleton count:',dict(sorted(D.items())))
for e in (5,6):
 for g in range(2,7):
  kill=sum(m for (k,t),m in D.items() if k==e and (0,4,6,8,9,10,12,13,14,15,16,17)[t]>12-g)
  print('graph',e,'assuming >=',g,'killed by singleton',kill)
