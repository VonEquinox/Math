from functools import reduce
from collections import Counter
from struct import unpack
from itertools import combinations,product
from operator import xor
import gzip,sys
P,Q=15,63; C=int(sys.argv[2],16); J=P^Q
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
def goodgroups(E,ce):
 if ce<4:return False
 S=[r for r in E if r.bit_count()in(4,6)]
 kmax=5 if ce==6 else ce-1
 A={a:[]for a in (P,J,C,C^Q)}
 for k in range(1,kmax-1):
  for v in combinations(range(len(S)),k):
   g=reduce(xor,(S[j]for j in v),0)
   if g not in A:continue
   z=sum(1<<j for j in v);ra=sum(S[j].bit_count()==6 for j in v)
   if ra<=1:A[g].append((z,ra))
 for p,q,r in [(P,P,v)for v in A]+[(P,C,C^Q)]:
  for a,ar in A[p]:
   for b,br in A[q]:
    if a&b or ar+br>1 or (a|b).bit_count()>=kmax:continue
    for c,cr in A[r]:
     if (a|b)&c==0 and ar+br+cr<=1 and (a|b|c).bit_count()<=kmax:return True
 return False
T=Counter();K=Counter();fg=0
reader=gzip.open if sys.argv[1].endswith('.gz')else open
with reader(sys.argv[1],'rb')as f:
 N,=unpack('<i',f.read(4))
 for idx in range(N):
  mu,k=unpack('<ii',f.read(8));S=unpack('<'+'H'*k,f.read(2*k));V=span((P,Q,*S))
  if C not in V or len(V)!=128:continue
  fg+=mu;E=span(e for e in V if e.bit_count()==2);ed=len(E).bit_length()-1;T[ed]+=mu
  if ed<4 or ed>6 or P not in E or not goodgroups(E,ed):continue
  B=part(E)
  if ed==6:
   z=next(r for r in V if r not in E)
   m=sum((z&b).bit_count()%2 for b in B);assert m in (4,6)
   if m==6:continue
  K[ed]+=mu;print(idx,mu,ed,len(S),*B,*S)
assert fg==200787
print('true physical rank7',dict(T),'kept',dict(K),sum(K.values()),file=sys.stderr)
