"""True rank-five native slope for the fully saturated 1+3 small axis.
If the big group is noncoplanar it necessarily has the SAME slope, being
inside W plus the unique calibrated source. Remove all four small-axis
failure edges before counting complete large-axis targets."""
from t10_small5_q16_atlas import typ,sig,actual
from real_rays import *
from t10_last8_exact_pencil import shape
from itertools import combinations
from collections import Counter
import json
G=json.loads((P/'rank5_all_real_graph_zeros.json').read_text());D=json.loads((P/'t10_r2_small_cycles.json').read_text())
from native_global_balance_joint_exact import Gp
DS={sum(1<<g[j]for j in range(30)if d>>j&1)for d,*_ in D if d.bit_count()==4 for g,r in Gp};assert len(DS)==195
Q=actual()[-1];L=[];RR=Counter();F=Counter();GCT=Counter()
for t,(E,Z,meta) in enumerate(G):
 w=meta[0][-1];deg=Counter(x for e in E for x in e);K=sorted(x for x,k in deg.items()if k>=2)
 for C in combinations(K,4):
  C=set(C);m=sum(1<<j for j,e in enumerate(E)if set(e)<=C)
  if m.bit_count()!=4:continue
  GCT[w,'exact 4-cycle']+=1
  if m not in DS:continue
  GCT[w,'coplanar actual K6 cycle masks']+=1
  typ0=[typ(Z[x])for x in C]
  qs=[]
  for qi,(q,f,v)in enumerate(Q):
   if any(not sig(q,k)for k in typ0):continue
   ss=ker([f,*sum((list(shape(Z[x])[1])for x in C),[])])
   if ss:qs.append((qi,len(ss)))
  if not qs:continue
  GCT[w,"real height q16 orbit passes"]+=1
  for b in sorted(C):
   # The small group is only test using its four exact shared shapes.
   # The remaining axis must complete >=7 actual other columns.
   c0=0;nn=0
   for k in range(3,min(7,len(K))+1):
    for J in combinations([x for x in K if x!=b],k-1):
     S=set(J)|{b};mm=sum(1<<j for j,e in enumerate(E)if not m>>j&1 and set(e)<=S)
     if mm.bit_count()+7-k<7:continue
     from t10_grid_terminal import orders
     if not orders(tuple(sorted(Z[x]for x in J)),2,3):continue
     c0+=1;L.append((t,m,b,sorted(C),sorted(S),mm,qs))
   F[w,int(c0>0)]+=1;RR[m]+=c0
print('physical 4-cycle necessary gate',dict(sorted(GCT.items())),flush=True)
print('4 smaller col shared cycle, geometric marks and disjoint full-rank big≥7 possibilities',dict(F),'remaining',len(L),'smaller masks',len({z[1]for z in L}),flush=True)
(P/'t10_small3_disjoint_slope.json').write_text(json.dumps(L,separators=(',',':'))+'\n')
