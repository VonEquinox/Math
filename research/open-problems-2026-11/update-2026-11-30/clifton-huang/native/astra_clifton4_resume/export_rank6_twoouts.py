from collections import Counter
from itertools import permutations
from functools import reduce
from operator import xor
from struct import unpack
import gzip,sys
P,Q,C=15,63,0x82c;N=[0]*2
def span(S):
 A={0}
 for x in S:
  if x not in A:A|={y^x for y in A}
 return A
with gzip.open(sys.argv[1],'rb')as f:
 n,=unpack('<i',f.read(4));T=Counter()
 for i in range(n):
  mu,k=unpack('<ii',f.read(8));S=unpack('<'+'H'*k,f.read(k*2));V=span((P,Q,*S))
  if len(V)!=128:continue
  E=span(x for x in V if x.bit_count()==2)
  if len(E)!=64 or P not in E:continue
  u=next(x for x in V if x not in E)
  B=[];done=0
  for j in range(12):
   if done>>j&1:continue
   b=sum(1<<h for h in range(12)if h==j or ((1<<h)|(1<<j))in E);B.append(b);done|=b
  rz=sum(((u&b).bit_count()%2)<<j for j,b in enumerate(B))
  if rz.bit_count()!=4:continue
  assert len(B)==6
  K=C in E;T[K]+=mu;N[K]+=1
  print(i,mu,rz,int(K),*B)
print('z4 hosts',dict(T),N,file=sys.stderr)
