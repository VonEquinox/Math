"""Independent direct clause search: one actual selector per true marker,
at most one extra shape. Uses Python integer cell sets and the leaf
rectangle cover cond, rather than the C++ finite-domain propagation.
"""
from pathlib import Path
from itertools import combinations,combinations_with_replacement
from collections import Counter
import json
P=Path(__file__).resolve().parent
D=json.loads((P/'q16_theta_ray_lift.json').read_text());L=[a[-2]for a in D['L']];H=[a[-1]for a in D['L']]
E=[(i,j)for j,h in enumerate(L)for i in range(16)if h>>i&1];assert len(E)==84
m=[(R[0],j)for i,j,R in D['marks']]
g=[[]for i in range(16)];a0=[]
for t in range(1,65536):
 j=[j for j,h in enumerate(H)if t&h==t]
 if not j:continue
 c=sum(1<<k for k,(i,v)in enumerate(E)if v in j and t>>i&1)
 M=[z for z,(i,v)in enumerate(m)if v in j and t>>i&1];assert len(M)<=1
 if M:g[M[0]].append((t,c))
 a0.append((t,c))
assert all(len(L0)==4 for L0 in g)and len(a0)==110
U=(1<<len(E))-1
R=set()
for (et,a),(ft,b) in combinations_with_replacement([(0,0),*a0],2):
 e=a|b
 stk=[]
 def go(uncover,left):
  if not left:
   if uncover:return
   R.add(tuple(sorted([et,ft,*stk])));return
  A=list(left);contract=[]
  if uncover:
   c=uncover
   choice=None;chosen=None
   while c:
    b=c&-c;c^=b
    cand=[j for j in A if any(z&b for t,z in g[j])]
    if not cand:return
    if chosen is None or len(cand)<len(chosen):
     chosen=cand;choice=b
     if len(cand)==1:break
   # Include every possible owner of the chosen one true cell. No later
   # group is dropped so multiple equivalent orders are deduped safely.
   for j in chosen:
    for t,z in g[j]:
     if z&choice:
      stk.append(t);go(uncover&~z,left-{j});stk.pop()
   return
  j=min(left)
  for t,z in g[j]:
   stk.append(t);go(0,left-{j});stk.pop()
 go(U&~e,set(range(16)))
C={tuple(map(int,l.split()))for l in (P/'q16_near18_support18.dat').read_text().splitlines()[1:]}
assert R==C and len(R)==152260
print('PASS independent true near-18 primitive support portfolios',len(R),flush=True)
