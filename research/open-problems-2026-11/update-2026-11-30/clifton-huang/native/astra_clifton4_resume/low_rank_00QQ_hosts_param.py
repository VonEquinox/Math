"""Complete low-rank physical host spaces for the central P,Q,C with their common stabilizer."""
from collections import Counter,defaultdict
from itertools import combinations
from math import prod
import sys
P,Q,C=15,63,(int(sys.argv[1],16)if len(sys.argv)>1 else 0x82c)
def span(S):
 A={0}
 for r in S:
  if r not in A:A|={r^s for s in A}
 return A
def rref(S):
 A=[0]*8
 for v in S:
  for j in range(8):
   if v>>j&1 and A[j]:v^=A[j]
  if v:
   j=(v&-v).bit_length()-1;A[j]=v
   for t in range(j):
    if A[t]>>j&1:A[t]^=v
 return tuple(a for a in A if a)
def direct(k):
 for W in combinations(range(8),k):
  xy=[(i,j)for i,d in enumerate(W)for j in range(d+1,8)if j not in W]
  for z in range(1<<len(xy)):
   y=[1<<d for d in W]
   for q,(i,j) in enumerate(xy):y[i]|=(z>>q&1)<<j
   yield tuple(y)
L=span([P,Q,C]);co={x:0 for x in L};lp=[0]
for r in range(4096):
 if r.bit_count()%2 or r in co:continue
 n=len(lp)
 for i in range(n):
  a=lp[i]^r
  for u in L:co[a^u]=i+n
  lp.append(a)
assert len(lp)==256
gr=defaultdict(list)
for i in range(12):gr[(P>>i&1,Q>>i&1,C>>i&1)].append(i)
per=[]
for l in gr.values():
 for i,j in zip(l,l[1:]):
  per.append([co[a if ((a>>i)^(a>>j))&1==0 else a^(1<<i)^(1<<j)]for a in lp])
checks=[1,255,10795,97155]
total=0
for k in range(4):
 seen=set();nom=keep=orbs=0;alt=Counter()
 for b in direct(k):
  if b in seen:continue
  qq=[b];seen.add(b);q=0
  while q<len(qq):
   u=qq[q];q+=1
   for t in per:
    s=rref(t[i]for i in u)
    if s not in seen:seen.add(s);qq.append(s)
  m=len(qq);orbs+=1;nom+=m
  V={v^t for v in span(lp[r]for r in b)for t in L};E=span(v for v in V if v.bit_count()==2)
  a=sorted(v for v in V if v.bit_count()in(4,6));e=len(E).bit_length()-1
  if e==k+3 or len(a)<7 or len(span([P,Q,C,*a]))!=len(V):continue
  seenB=0;bs=[]
  for j in range(12):
   if seenB>>j&1:continue
   x=sum(1<<t for t in range(12)if j==t or (1<<j|1<<t)in E);seenB|=x;bs.append(x)
  assert len(bs)==12-e
  print(total,m,k+3,e,len(a),*bs,*a);total+=1;keep+=m;alt[e]+=m
 assert nom==len(seen)==checks[k]
 print('rank',3+k,'all',nom,'orbits',orbs,'kept',keep,'graphics',dict(alt),file=sys.stderr)
