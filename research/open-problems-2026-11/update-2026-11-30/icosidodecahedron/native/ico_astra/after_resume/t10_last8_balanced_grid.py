"""All true remaining six shared balanced endpoints have exact canonical
primitive support types. Keep their coefficients fully real and free.
The two 2×2 affine equalities in the 2×3 array give a rational nonnegative
kernel. Its exact primitive-ray support must make ALL specified coords
positive for even the relaxed grid to exist."""
from t10_colored_receiver import *
from real_rays import *
from native_global_balance_joint_exact import S as SS
from itertools import combinations
from functools import lru_cache
from collections import Counter
import subprocess,json
BASE=json.loads((P/'rank5_all_real_graph_zeros.json').read_text())
R,uses=getray(0);idx=[i for i,u in enumerate(uses)if u];R=[R[i]for i in idx];assert len(R)==12
M=(1<<32)-1
V=[sum(1<<i for i,h in enumerate(r)if h)for r in R]
def rawtype(m):
 q=[SS[j]for j,b in enumerate(raw)if b&m==m];assert q
 c=set()
 for u in range(1,4096):
  if not all(u&d==u for d in q):continue
  p=0
  for k,v in enumerate(V):
   if u>>k&1:p|=v
  if p==m:c.add(u)
 assert len(c)==1,(m,c)
 return next(iter(c))
@lru_cache(None)
def test(z):
 T=tuple(rawtype(M^k)for k in z);W=[(h,i)for h,m in enumerate(T)for i in range(12)if m>>i&1];n=len(W);assert n<=32
 S1=[1,-1,0,-1,1,0];S2=[1,0,-1,-1,0,1]
 A=[[r[i]*s[h]for h,i in W]+[0]*(32-n)for r in zip(*R)for s in (S1,S2)]
 A+=[[int(i==j)for i in range(32)]for j in range(n,32)]
 A=[r for r in A if any(r)]
 x=subprocess.run(['/tmp/ico9sixpure/elevenCoords'],input=' '.join(map(str,[len(A),*(u for r in A for u in r)]))+'\n',capture_output=True,text=True,check=True).stdout
 ca,b,p,*D=map(int,x.split());assert len(D)==33*ca
 B=0
 for i in range(ca):
  raw=D[33*i];assert raw>>n==0
  B|=raw
 return B==(1<<n)-1,(n,ca,B.bit_count()),T
L=json.loads((P/'t10_last8_truegrid_candidates.json').read_text());ob=[];ct=Counter()
for d,D,m,A in L:
 for z in A:
  p,num,g,b,S,out,gg,*_=z;assert len(gg)==6 and -1 not in gg
  ok,s,typ=test(tuple(gg))
  ct[ok,s]+=1;print('last true 2×3 primitive cone',d,D,'atlas',g,'shape types',typ,'full-support through grid',ok,s,flush=True)
  if ok:ob.append((d,D,m,z,typ))
print('last exact conservative cone total',dict(ct),'remain',len(ob),flush=True)
(P/'t10_last8_balanced_grid_candidates.json').write_text(json.dumps(ob,separators=(',',':'))+'\n')
