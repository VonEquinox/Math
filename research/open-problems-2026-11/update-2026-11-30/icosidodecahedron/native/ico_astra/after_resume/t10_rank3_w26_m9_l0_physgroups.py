from real_rays import *
from collections import Counter
from itertools import combinations
import json
S,_=data0();W=[list(w)for w in zip(*S)];p=ref(W)[0];W=[tuple(w[i]for i in p)for w in W]
G=json.loads((P/'t10_rank3_w26_m9_l0_coplanar_survivors.json').read_text())
M0=json.loads((P/'t10_rank3_w26_m9_base_graphs.json').read_text())
EE=tuple(tuple(e)for e in json.loads((H/'ten_nine/k6Native.json').read_text())['edge'])
def br(c):
 for j in c:
  a,b=EE[j];P0={a}
  while True:
   n=len(P0)
   for k in c:
    if j==k:continue
    a0,b0=EE[k]
    if a0 in P0 or b0 in P0:P0|={a0,b0}
   if len(P0)==n:break
  if b not in P0:return j
 return -1
@lru_cache(None)
def rank(k):return len(ref([W[i]for i in k])[0])
C=Counter();Z=[]
for z in G:
 r,ix,b,ex,R,DD,g=z
 SS=[tuple(a)for a in g if len(a)>1];a,c=SS
 E,V,Y,F=M0[ix]
 h=br(tuple(j for j in range(30)if ex>>j&1))
 q=() if h<0 else tuple(i for i,S in enumerate(SS)if rank(S+(h,))==3)
 C['joint 2-plane dimension',rank(a+c)]+=1
 C['merge modes',h>=0,len(q)]+=1
 C['b contacts both',tuple(sum(F[b]>>j&1 for j in S)for S in SS)]+=1
 Z.append((z,q))
print('two actual rooted squares remaining W26',dict(C),flush=True)
(P/'t10_rank3_w26_m9_l0_physgroups.json').write_text(json.dumps(Z,separators=(',',':'))+'\n')
