"""Exact six-node residual triangle support and antipodal two-edge support
primitive certificates for heavy planar axes; compute only orbit reps."""
from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
from native_graph_disconnected_k2_types import getray
from itertools import combinations,product
import json
e=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']; a={tuple(x):j for j,x in enumerate(e)}
P2={sum(1<<a[i,j]for i,j in [(q,s),(s,q)])for q,s in combinations(range(6),2)}
P3={sum(1<<a[i,j]for i,j in zz)for q,s,t in combinations(range(6),3)for zz in product(((q,s),(s,q)),((q,t),(t,q)),((s,t),(t,s)))}
assert len(P2)==15 and len(P3)==160
def pm(m,g):return sum(1<<g[j]for j in range(30)if m>>j&1)
def phys(orb):
 E=set(orb);out=[]
 while E:
  d=min(E);o={pm(d,g)for g,r in Gp}
  assert o<=E;E-=o
  out.append((d,sorted(o)))
 return out
Q={}
def minn(S):return sorted({m for m in S if not any(n!=m and n&m==n for n in S)})
for d,o in phys(P2)+phys(P3):
 raw,SS=getray(d);sign=[];B=[[],[]];j=next(i for i in range(30)if d>>i&1)
 for r,k in zip(raw,SS):
  s=sum(x*y for x,y in zip(A[j],r))
  if s and k.bit_count()>=2:B[s>0].append(sum(1<<i for i,x in enumerate(r)if x))
 Q[d]=(o,*map(minn,B))
 print('genuine full physical cone',d,'orbit',len(o),'all extreme',len(raw),'signed minimal support',list(map(len,Q[d][1:])),flush=True)
(P/'t11_triangle_gamma_data.json').write_text(json.dumps(Q,separators=(',',':'))+'\n')
