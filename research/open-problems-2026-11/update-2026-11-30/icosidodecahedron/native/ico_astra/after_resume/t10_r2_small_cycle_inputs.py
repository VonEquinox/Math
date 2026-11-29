"""Physical small-axis failure mask enumeration for remaining 6+3 and
6+4 planar layouts. Both line classes are separately circulating; the
small class lies on a physical affine plane by the same actual base.
Big class coverage uses both signs of a 2+3 common residual axis."""
from real_rays import *
from native_global_balance_joint_exact import Gp
from native_graph_disconnected_k2_types import getray
from original_eleven_cone_game import A
from refined_cnf import load
from itertools import combinations,product
from collections import Counter
from functools import lru_cache,reduce
from operator import or_
import json
W=list(map(list,zip(*load(False))));p=ref(W)[0];W=[[r[i]for i in p]for r in W]
out=[]
for I in combinations(range(30),3):
 b=sum(1<<i for i in I)
 if any(b&t==b for t in out):continue
 X=ker([W[i]for i in I]);assert len(X)==1
 f=X[0];v=sum(1<<i for i,r in enumerate(W)if sumq(mul(x,y)for x,y in zip(f,r))==O)
 out.append(v)
E=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
def sc(j):return tuple(i for i in range(30)if j>>i&1)
@lru_cache(None)
def flow(j):
 ed=sc(j);ng=[[]for i in range(6)]
 for i in ed:
  a,b=E[i];ng[a].append((b,i));ng[b].append((a,i))
 if any(len(a)==1 for a in ng):return False
 for i in ed:
  a,b=E[i];S={a};U=[a]
  for t in U:
   for q,j0 in ng[t]:
    if j0!=i and q not in S:S.add(q);U.append(q)
  if b not in S:return False
 return True
@lru_cache(None)
def supportnode(d):
 return reduce(or_,(1<<u for i in sc(d)for u in E[i]),0)
def perm(m,g):return sum(1<<g[j]for j in sc(m))
def msk(s):return sum(1<<j for j in s)
C=set()
for n in [4,5]:
 for m in out:
  if m.bit_count()<n:continue
  for J in combinations(sc(m),n):
   d=msk(J)
   if flow(d):C.add(d)
print('physical small size4/5 coplanar full edge-flow masks',dict(Counter(m.bit_count()for m in C)),flush=True)
left=C.copy();B0=[];ct=Counter()
for d in sorted(C):
 if d not in left:continue
 G={perm(d,g)for g,r in Gp};assert G<=left
 left-=G
 V,X=getray(d);j=sc(d)[0];used=[(sum(a*b for a,b in zip(A[j],x)),h&~d)for x,h in zip(V,X)if h.bit_count()>=2]
 f0=[]
 for b in [1,-1]:
  U={h for v,h in used if v*b>0};f0.append(sorted(u for u in U if not any(v!=u and v&u==u for v in U)))
 F=[]
 for k in [2,3]:
  F.append([sorted({reduce(or_,I,0)for I in combinations(U,min(len(U),r))})for U,r in zip(f0,[k,5-k])])
 base=11-d.bit_count()
 M={a&b for f in F for a,b in product(*f)if (a&b).bit_count()>=base}
 M=sorted(m for m in M if not any(k!=m and k&m==m for k in M))
 if not M:print('receiver branch none signed unions',d,len(G),flush=True);continue
 ps={}
 for n in range(base,9):
  U={msk(j)for a in M for j in combinations(sc(a),n)}
  U=sorted(m for m in U if flow(m)and supportnode(m|d)==63)
  ps[n]=U
 B0.append((d,len(G),M,ps));print('small class',d,len(G),'sign envelopes',len(M),'sizes',[(n,len(U))for n,U in ps.items()],flush=True)
 for s,X in ps.items():ct[d.bit_count(),s]+=len(X)
print('physical fixed-exterior representatives',len(B0),'all bounded big groups relative to archives',dict(ct),flush=True)
(P/'t10_r2_small_cycles.json').write_text(json.dumps(B0,separators=(',',':'))+'\n')
