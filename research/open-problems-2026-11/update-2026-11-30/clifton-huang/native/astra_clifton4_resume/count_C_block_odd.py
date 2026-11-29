from collections import Counter
from struct import unpack
import gzip,sys
P,Q,C=15,63,0x82c
def span(S):
 A={0}
 for x in S:
  if x not in A:A|={s^x for s in A}
 return A
H=Counter();X=Counter();Y=Counter()
with gzip.open(sys.argv[1],'rb')as f:
 N,=unpack('<i',f.read(4))
 for _ in range(N):
  m,k=unpack('<ii',f.read(8));S=unpack('<'+'H'*k,f.read(2*k));V=span((P,Q,*S))
  E=span(r for r in V if r.bit_count()==2);e=len(E).bit_length()-1
  if e<4 or P not in E:continue
  assert Q in E
  seen=0;bs=[]
  for i in range(12):
   if seen>>i&1:continue
   B=sum(1<<j for j in range(12)if i==j or (1<<i|1<<j)in E);seen|=B;bs.append(B)
  j=sum((b&C).bit_count()%2 for b in bs)
  code=int(C in V);possible=(code and j==0) or (not code and j==2)
  H[e,code,j]+=m
  if possible:
   X[e]+=m
   if e==7 and not code:continue
   if e==6:
    v=next(x for x in V if x not in E)
    if sum((b&v).bit_count()%2 for b in bs)==6:continue
   Y[e]+=m
print('all matched geometry',sum(H.values()), 'old rank distribution by C membership and odd blocks',dict(sorted(H.items())))
print('positions for genuine intrinsic rank7 and central 00PP/0PQJ',sum(X.values()),dict(sorted(X.items())))
print("combined with all proven full-graphic and rank-six/weight-six exclusions",sum(Y.values()),dict(sorted(Y.items())))
