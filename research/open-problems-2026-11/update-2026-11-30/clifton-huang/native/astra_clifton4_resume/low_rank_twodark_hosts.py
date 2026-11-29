"""Genuine ranks 4 and 5, physical bitset space containing P,Q; no artificial graph saturation."""
from collections import Counter,defaultdict
from itertools import combinations
import sys
P,Q=15,63;C=int(sys.argv[1],16);k=int(sys.argv[2])-2
assert k in (2,3,4)
def span(S):
 V={0}
 for x in S:
  if x not in V:V|={v^x for v in V}
 return V
def rref(S):
 A=[0]*9
 for v in S:
  for j in range(9):
   if v>>j&1 and A[j]:v^=A[j]
  if v:
   j=(v&-v).bit_length()-1;A[j]=v
   for t in range(j):
    if A[t]>>j&1:A[t]^=v
 return tuple(x for x in A if x)
def direct():
 for W in combinations(range(9),k):
  rem=[(i,j)for i,d in enumerate(W)for j in range(d+1,9)if j not in W]
  for t in range(1<<len(rem)):
   zz=[1<<d for d in W]
   for z,(i,j) in enumerate(rem):zz[i]|=(t>>z&1)<<j
   yield tuple(zz)
L=span([P,Q]);co={v:0 for v in L};base=[0]
for v in range(4096):
 if v.bit_count()%2 or v in co:continue
 n=len(base)
 for i in range(n):
  t=base[i]^v
  for u in L:co[t^u]=i+n
  base.append(t)
assert len(base)==512
gr=defaultdict(list)
for i in range(12):gr[(P>>i&1,Q>>i&1,C>>i&1)].append(i)
per=[]
for l in gr.values():
 for i,j in zip(l,l[1:]):
  per.append([co[a if (((a>>i)^(a>>j))&1)==0 else a^(1<<i)^(1<<j)]for a in base])
z=Counter();seen=set();f=0;n=0
for b in direct():
 if b in seen:continue
 t=[b];seen.add(b)
 for g in t:
  for p in per:
   a=rref(p[v]for v in g)
   if a not in seen:seen.add(a);t.append(a)
 n+=len(t)
 V={a^b for a in span(base[v]for v in b)for b in L};assert len(V)==1<<(k+2)
 E=span(a for a in V if a.bit_count()==2);eg=len(E).bit_length()-1
 S=tuple(sorted(x for x in V if x.bit_count()in (4,6)))
 if len(S)<7 or E==V or len(span([P,Q,*S]))!=len(V):continue
 best=sum(x.bit_count()==4 for x in S)+int(any(x.bit_count()==6 for x in S))
 if best<7:continue
 f+=1;z[eg]+=len(t)
 U=[];d=0
 for i in range(12):
  if d>>i&1:continue
  h=sum(1<<j for j in range(12)if j==i or (1<<j|1<<i)in E);U.append(h);d|=h
 assert eg==12-len(U)
 print(f,len(t),k+2,eg,len(S),int(C in V),*U,*S)
assert n==len(seen)=={2:43435,3:788035,4:3309747}[k],(n,len(seen))
print('Total labelled',n,'accepted',sum(z.values()),'orbits',f,'graphic dims',dict(z),file=sys.stderr)
