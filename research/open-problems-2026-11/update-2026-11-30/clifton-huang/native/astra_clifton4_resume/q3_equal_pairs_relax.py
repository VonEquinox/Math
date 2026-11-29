"""Necessary quotient feasibility. Search over all physical 4-label normalized half/integer row types within full template bounds."""
from itertools import product,combinations_with_replacement
from collections import defaultdict,Counter
import sys
pts=(1,2,4,8,3,5,6)
B=range(-28,32)
F=defaultdict(set)
for x,y,z in product(B,repeat=3):
 w=4-x-y-z
 if w not in B:continue
 q=(x%4,y%4,z%4,w%4)
 m=0
 for j,t in enumerate((x,y,z,w,x+y,x+z,y+z)):
  if t==2:m|=1<<j
 if m:F[q].add(m)
I=defaultdict(set)
for q,H in F.items():
 if not any(t%2 for t in q):I[sum((t//2)<<j for j,t in enumerate(q))]|=H
def pair(m,n):return tuple((m>>j&1)+(n>>j&1) for j in range(7))
def union(A,B):return {pair(a,b)for a in A for b in B}
H=defaultdict(set);L=defaultdict(set)
for a,A in I.items():L[a]=union(A,A)
L={a:[h for h in v if not any(h!=g and all(x<=y for x,y in zip(h,g))for g in v)]for a,v in L.items()}
for q,A in F.items():
 for a in I:
  r=tuple(((2*(a>>i&1))-q[i])%4 for i in range(4))
  if r in F:H[a]|=union(A,F[r])
H={a:[h for h in v if not any(h!=g and all(x<=y for x,y in zip(h,g))for g in v)]for a,v in H.items()}
print('raw-compatible high', {a:len(v)for a,v in H.items()},'low', {a:len(v)for a,v in L.items()})
def chk():
 for a,A in I.items():
  h=H[a];l=[(b,x)for b,V in L.items()for x in V]
  for m in A:
   tar=[4-(m>>j&1) for j in range(7)]
   for i in range(len(h)):
    for j in range(i,len(h)):
     d=[max(0,k-x-y)for k,x,y in zip(tar,h[i],h[j])]
     if max(d)>4:continue
     for b,p in l:
      u=[d0-p0 for d0,p0 in zip(d,p)]
      if max(u)>2:continue
      for c,q in l:
       if a not in [0,b,c,b^c]:continue
       if all(x<=y for x,y in zip(u,q)):return a,m,h[i],h[j],b,p,c,q
print(chk())
