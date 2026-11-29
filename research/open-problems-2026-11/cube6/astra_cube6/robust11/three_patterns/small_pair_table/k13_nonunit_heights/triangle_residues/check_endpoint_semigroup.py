"""Standard library standalone: reads raw native integer normals, not the modular or LP construction, and obtains a constructive even-scale conductor by Dijkstra on residue classes."""
from pathlib import Path
import sys,re,heapq,json
p=Path(__file__).resolve().parent;I=range(7);V=set(I);extra={(0,1):3,(0,4):2,(1,4):2,(3,4):2};pts=[tuple(i for i in I if j>>i&1)for j in range(128)]
def verify(f):
 b=json.loads(f.read_text());d=b['scale'];assert d>0 and d%2==0;R=b['rows'];assert all(type(x)==int and x>0 and len(r)==7 and sum(r)==2 and all(type(v)==int and v<=1 for v in r)for r,x in R)and sum(x for _,x in R)==32*d
 for u in pts:
  s=u if len(u)<=3 else tuple(sorted(V-set(u)));n=0 if not s else d*(26+extra.get(s,0))//2
  assert sum(n for r,n in R if sum(r[i]for i in u)==1)==n
 return d
alts={};fs=list(p.glob('h5-endpoint-scale*-modular.json'))+list(p.glob('h5-endpoint-scale*-vertex.json'));keys=sorted({int(re.search(r'scale(\d+)-',f.name)[1])for f in fs});ds={int(re.search(r'scale(\d+)-',f.name)[1]):f for f in fs};g0=keys[0];n=g0//2;P=[None]*n;A=[10**8]*n;A[0]=0;q=[(0,0)]
while q:
 x,r=heapq.heappop(q)
 if x!=A[r]:continue
 for d in keys:
  j=(r+d//2)%n;y=x+d
  if y<A[j]:A[j]=y;P[j]=(r,d);heapq.heappush(q,(y,j))
assert max(A)<10**8;pool=sorted({g0}|{d for t in P if t for r,d in [t]});assert all(verify(ds[d])==d for d in pool);print('PASS all',len(pool),'distinct generator certificates individually multiplied on all 128 Boolean sets, smallest true scale',g0,'generators',pool);print('Apery proper positive residue hull',A);print('PASS each even d >=',max(A)-g0+2,'has a positive true realization with 32d sheets; sufficient threshold only; max previous unsupported by these generators',max(A)-g0)
