"""Exact all H3-orbits of one-nonzero-failure-axis cones.
Signed primitive witnesses put a rigorous whole-column cover cap
on the actual original 2+4 or 3+3 makeshift grid sources."""
from real_rays import *
from original_eleven_cone_game import A
from native_graph_disconnected_k2_types import getray
from native_global_balance_joint_exact import Gp
from itertools import product,combinations
from collections import Counter,defaultdict
import json
def mm(a):
 n=0
 for x in a:n|=x
 return n
def pm(m,g):return sum(1<<g[j]for j in range(30)if m>>j&1)
e=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']; a={tuple(x):j for j,x in enumerate(e)}
R2={sum(1<<a[i,j]for i,j in [(q,s),(s,q)])for q,s in combinations(range(6),2)}
R3={sum(1<<a[i,j]for i,j in zz)for q,s,t in combinations(range(6),3)for zz in product(((q,s),(s,q)),((q,t),(t,q)),((s,t),(t,s)))}
assert len(R2)==15 and len(R3)==160
def maxm(S):return tuple(sorted(s for s in set(S)if not any(s&r==s and s!=r for r in S)))
def cc(U,d):
 B={()}
 if not U:return ()
 for q in combinations(U,min(len(U),d)):
  B.add(mm(q))
 return maxm(B-{()})
@lru_cache(None)
def bridges(B):
 L=[tuple(q)for j,q in enumerate(e)if B>>j&1]
 for i,(u,v) in enumerate(L):
  x={u};n=0
  while n!=len(x):
   n=len(x)
   for j,(p,q) in enumerate(L):
    if i!=j and (p in x or q in x):x|={p,q}
  if v not in x:return True
 return False
Q=[];out={}
for C in (R2,R3):
 X=set(C)
 while X:
  d=min(X);orb={pm(d,g)for g,r in Gp}
  assert orb<=X;X-=orb
  raw,S=getray(d);j=next(j for j in range(30)if d>>j&1)
  B=[[],[]]
  for u,m in zip(raw,S):
   r=sum(x*y for x,y in zip(A[j],u))
   if r and m.bit_count()>=2:B[r>0].append(m)
  B=[maxm(s)for s in B]
  print('physical rank-one kernel',d,'orbit',len(orb),'raw rays',len(raw),'useful two-side types',[len(t)for t in B],flush=True)
  D=[]
  for c0 in (2,3):
   for cq in sorted({c0,6-c0}):
    Z=maxm(set((p&q)&~d for p,q in product(cc(B[0],cq),cc(B[1],6-cq))))
    n=max(map(int.bit_count,Z),default=0)
    F=[]
    for h in (8,9):
     Z0={sum(1<<i for i in q)for m in Z if m.bit_count()>=h for q in combinations([i for i in range(30)if m>>i&1],h)}
     f=[m for m in Z0 if not bridges(m)]
     F.append((h,len(Z0),len(f)));Q.extend((d,cq,h,m)for m in f)
    print(' true source sign counts',cq,6-cq,'max absolute',n,'F',F,flush=True)
    out[str((d,cq))]=list(Z)
(P/'t11_cone_primitive_envelopes.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
(P/'t11_cone_primitive_flow_survivors.json').write_text(json.dumps(sorted(set(Q)),separators=(',',':'))+'\n')
