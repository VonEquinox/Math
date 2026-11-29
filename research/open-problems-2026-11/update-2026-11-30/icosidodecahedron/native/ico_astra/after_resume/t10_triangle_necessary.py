"""Independent cone-sign footprints of the small (2,1) frequency group.
The 8 main failure columns are disjoint from a three-edge nonzero flow.
For each source of the five-slot main group fix just one true signed
primitive generator witness among its nonnegative cone representation;
its accessible targets must all tolerate that real generator's raw rows.
This necessary witness restriction is safe, not full NMF feasibility."""
from real_rays import *
from original_eleven_cone_game import A
from native_graph_disconnected_k2_types import getray
from native_global_balance_joint_exact import Gp
from itertools import product,combinations
from pathlib import Path
from collections import Counter
import json
def or0(a):
 v=0
 for x in a:v|=x
 return v
def ml(q,n):
 if n==0:return [0]
 if not q:return []
 # Multiple original factors may use the same witness; choosing fewer
 # distinct witnesses and adding others is always an upper envelope.
 r=min(len(q),n)
 return sorted({or0(u)for u in combinations(q,r)})
def p(m,g):return sum(1<<g[j]for j in range(30)if m>>j&1)
E=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
J={tuple(e):i for i,e in enumerate(E)};assert len(J)==30
T={sum(1<<k for k in u)for a,b,c in combinations(range(6),3)for u in product(*[[J[x,y],J[y,x]]for x,y in [(a,b),(a,c),(b,c)]])}
M=len(T);assert M==160
groups={}
while T:
 d=min(T);o={p(d,g)for g,r in Gp};assert o<=T;T-=o
 R,targets=getray(d)
 j=next(j for j in range(30)if d>>j&1)
 f=[sum(x*y for x,y in zip(A[j],r))for r in R]
 a=[[],[]]
 for v,m in zip(f,targets):
  if not v or m.bit_count()<2:continue
  a[v>0].append(m)
 def maximal(q):return sorted({m for m in q if not any(m!=r and m&r==m for r in q)})
 a=[maximal(u)for u in a]
 bag=set()
 for l in (2,3):
  for u,w in product(ml(a[0],l),ml(a[1],5-l)):
   k=(u&w)&~d
   if k.bit_count()>=8:bag.add(k)
 print('triangle representative',d,'actual orbit',len(o),'rays',len(R),'two signed universes',list(map(len,a)),'possible ≥8 target envelopes',len(bag),flush=True)
 for p0,g in list((p(d,g),g)for g,r in Gp):
  q0={p(b,g)for b in bag}
  groups.setdefault(p0,set()).update(q0)
assert len(groups)==160
equ=[sum(1<<j for j,e in enumerate(E)if x in e)for x in range(6)]
# Verify the six actual ten-vertex coplanar masks are precisely the stars
# of the K6 circulation atlas, not assuming transitivity implicitly.
from refined_cnf import load
S=load(False);WW=list(map(list,zip(*S)));k=ref(WW)[0]
V=[[a[j]for j in k]for a in WW]
assert all(len(ref([row for j,row in enumerate(V)if m>>j&1])[0])==3 for m in equ)
Q0=[]
R=Counter()
for d,B in groups.items():
 for m in equ:
  for s in combinations([i for i in range(30)if m>>i&1 and not d>>i&1],8):
   z=sum(1<<j for j in s)
   R['possible set by size and disjoint']+=1
   if not any(z&x==z for x in B):continue
   deg=Counter(x for j,q in enumerate(E)if(z|d)>>j&1 for x in q)
   if len(deg)<6 or min(deg.values())<2:continue
   Q0.append((d,z))
print('triangle-exterior eight coplanar actual candidates:',len(Q0),dict(R),flush=True)
(P/'t10_triangle_coplanar8_candidates.json').write_text(json.dumps(Q0,separators=(',',':'))+'\n')
(P/'t10_triangle_all_envelopes.json').write_text(json.dumps({d:sorted(B)for d,B in groups.items()},separators=(',',':'))+'\n')
