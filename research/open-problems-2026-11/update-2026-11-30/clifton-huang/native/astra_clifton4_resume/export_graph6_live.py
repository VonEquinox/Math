from functools import reduce
from collections import Counter
from struct import unpack
import gzip,sys
P,Q,C=15,63,0x82c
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
def signature(B):
 return tuple(sorted(tuple(sum(1 for j in range(12)if b>>j&1 and ((P>>j&1)+2*(Q>>j&1)+4*(C>>j&1))==t)for t in range(8))for b in B))
G=set();M=0
for L in (open(sys.argv[2])if len(sys.argv)>2 else []):
 if not L[0].isdigit():continue
 i,mu,yes,n,*B=L.split()
 if int(yes):
  G.add(signature([int(u,16)for u in B]));M+=int(mu)
n0=n=0
with gzip.open(sys.argv[1],'rb')as f:
 N,=unpack('<i',f.read(4))
 for idx in range(N):
  mu,k=unpack('<ii',f.read(8));S=unpack('<'+'H'*k,f.read(2*k));V=span((P,Q,*S))
  if C not in V or len(V)!=128:continue
  E=span(x for x in V if x.bit_count()==2)
  if len(E)!=64 or P not in E:continue
  B=part(E);z=next(x for x in V if x not in E)
  if sum((z&b).bit_count()%2 for b in B)!=4 or (G and signature(B)not in G):continue
  n+=1;n0+=mu
  print(idx,mu,len(S),*B,*S)
print('host orbits',n,'total label',n0,'expected',M,file=sys.stderr)
# The abstract stage counted only hosts that also meet the group conditions; this file may include weaker candidates where groups do not exist,
# which the exact first search stage will automatically eliminate.
