"""Ten uncalibrated with largest planar type 2+3. If 6 pair profiles and
1 original base complete 9 physical columns at a genuine common rank-five
slope, all 7 must be different shared endpoints. The slope atlas says only
20/22 directions can do it. Check the six h_{ij} are a true additive grid."""
from itertools import permutations,combinations
from collections import Counter
from functools import lru_cache
import json
from real_rays import *
from t10_grid_terminal import orders
@lru_cache(None)
def support(vv):
 n=len(vv);out=0
 for k in range(1,n+1):
  for J in combinations(range(n),k):
   K=ker(list(zip(*(vv[t]for t in J))))
   if len(K)!=1:continue
   s=[sign(x)for x in K[0]]
   if min(s)>0 or max(s)<0:out|=sum(1<<j for j in J)
 return out
def check(V,Z,fs):
 d={Z[k]:k for k in fs};assert len(d)==6
 A=[]
 for u in orders(tuple(sorted(d)),2,3):
  v=tuple(d[k]for k in u)
  sig1=[1,-1,0,-1,1,0];sig2=[1,0,-1,-1,0,1]
  def scale(a,s):return a if s==1 else tuple(neg(x)for x in a)if s==-1 else (O,)*len(a)
  W=tuple(scale(V[i],s)+scale(V[i],r)for i,s,r in zip(v,sig1,sig2))
  if support(W)==63:A.append(v)
 return A
a=json.loads((P/'rank5_all_real_graphs.json').read_text())
for g,meta in a:
 d=Counter(x for e in g for x in e);ids=[k for k,v in d.items()if v>=2]
 mx=[0]*8
 for k in range(4,8):
  for I in combinations(ids,k):
   c=set(I);w=sum(x in c and y in c for x,y in g);mx[k]=max(mx[k],w)
 assert max(mx[k]+7-k for k in range(7))<=8
 if mx[7]>=9:assert all(z==20 or z==22 for _,_,z in meta)
out=[];cc=Counter()
for w,beta,V,E,Z in models((20,22)):
 T=Counter(v for e in E for v in e);nice=[v for v,k in T.items()if k>=2]
 for S in combinations(nice,7):
  aa=set(S);M=sum(1<<j for j,e in enumerate(E)if set(e)<=aa)
  if M.bit_count()<9:continue
  assert M.bit_count()==9
  for b in S:
   fs=tuple(x for x in S if x!=b);tt=check(V,Z,fs)
   cc[w,'all']+=1
   if tt:cc[w,'feasible']+=1;out.append((w,M,b,fs,tt))
print('t10 rank-five genuine nine-column 2×3 exact projective grid',dict(cc),'survive',len(out),flush=True)
(P/'t10_rank5_big9_cases.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
