"""Five-target exact smaller-axis endpoint census."""
from t10_grid_terminal import orders
from real_rays import *
from native_global_balance_joint_exact import Gp
from collections import Counter,defaultdict
from itertools import combinations
import json
G=json.loads((P/'rank5_all_real_graph_zeros.json').read_text());D0=json.loads((P/'t10_r2_small_cycles.json').read_text());D={sum(1<<g[j]for j in range(30)if m>>j&1)for m,*_ in D0 if m.bit_count()==5 for g,r in Gp};assert len(D)==24
L=[];T=Counter()
for i,(E,Z,meta)in enumerate(G):
  degree=Counter(x for e in E for x in e);V=sorted(x for x,k in degree.items()if k>=2);w=meta[0][-1]
  for k in (4,5):
   for C in combinations(V,k):
    C=set(C);M=sum(1<<j for j,e in enumerate(E)if set(e)<=C)
    if M.bit_count()!=k:continue
    for d in D:
     if d&M!=M:continue
     for b in C:
      T[w,k,'geometric']+=1
      p=orders(tuple(sorted(Z[x]for x in C if x!=b)),2,2)
      if p:L.append((d,i,b,sorted(C),M,list(p)));T[w,k,'raw additive']+=1
print('five actual small-group fit and raw 2×2 profile counts',dict(T),'raw pass',len(L),flush=True)
(P/'t10_small5_atlas_cases.json').write_text(json.dumps(L,separators=(',',':'))+'\n')
