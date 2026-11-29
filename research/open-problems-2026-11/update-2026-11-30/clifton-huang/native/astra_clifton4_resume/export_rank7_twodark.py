from functools import reduce
from collections import Counter
from struct import unpack
from itertools import combinations
from operator import xor
import gzip,sys
P,Q=15,63;C=int(sys.argv[2],16);J=P^Q;D=int(sys.argv[3])if len(sys.argv)>3 else 0
def span(S):
 V={0}
 for x in S:
  if x not in V:V|={y^x for y in V}
 return V
def part(E):
 seen=0;out=[]
 for i in range(12):
  if seen>>i&1:continue
  b=sum(1<<j for j in range(12)if i==j or (1<<i|1<<j)in E);out.append(b);seen|=b
 return out
T=Counter();K=Counter();N0=0
reader=gzip.open if sys.argv[1].endswith('.gz')else open
with reader(sys.argv[1],'rb')as f:
 N,=unpack('<i',f.read(4))
 for idx in range(N):
  mu,k=unpack('<ii',f.read(8));S=unpack('<'+'H'*k,f.read(2*k));V=span((P,Q,*S))
  if len(V)!=128:continue
  E=span(r for r in V if r.bit_count()==2);e=len(E).bit_length()-1
  if P not in E or e<5:continue
  B=part(E)
  cb=sum((C&b).bit_count()%2 for b in B)
  if C in V:
   if cb:continue
  elif cb!=2:continue
  else:
   a,b=(u for u in B if (C&u).bit_count()%2)
   if C^(a&-a)^(b&-b) not in V:continue
  if e==6:
   z=next(r for r in V if r not in E);zwt=sum((z&b).bit_count()%2 for b in B)
   if C==0x82c and zwt==6:continue # documented joint exact rank-six closure only in central geometry
  if e==7 and C==0x82c and C not in V:continue # all-good graph: documented four-dimensional central exact quotients (do not use this skip more generally)
  T[e]+=mu
  if D and e!=D:continue
  K[e]+=1;print(idx,mu,e,len(S),*B,*S)
print('labelled',dict(T),'printed reps',dict(K),file=sys.stderr)
