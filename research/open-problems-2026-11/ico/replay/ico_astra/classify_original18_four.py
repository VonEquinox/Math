"""Original potential real 18-vertex intermediary with four native vertices: all four are true height defect, since <=3 true failures require 20 generators. All 26 others crossed with <=14 sources. Sum(|rich incidence|-3)>=10 over pairwise <=1 intersections. Exact-real slope subspaces for all 19 genuine four-defect supports; no assertion of classification until each terminal subspace tested."""
from original17_all_fourdef import h,reb
import original17_highface_matching as mm
from original17_highface_finish import *
from pathlib import Path
from collections import Counter
from itertools import combinations
from functools import lru_cache
import json
def go(D):
 m='_'.join(map(str,D));S=h/('original17_fourdef_'+m)if D!=(0,1,2,3)else h;d=h/'original18_fourdef';d.mkdir(exist_ok=True);z=json.loads((S/'original17_true_highface_masks.json').read_text());L=sorted([(v['mask'],tuple(tuple(u)for u in v['h']))for v in z],key=lambda z:(-z[0].bit_count(),z));dim=(5 if D==(0,1,2,3)else len((S/'native.dat').read_text().splitlines()[1].split())//2)
 Hm=[[[((a+118*b)%251)for a,b in zip(v[::2],v[1::2])]for v in hs]for m,hs in L];W=[a.bit_count()-3 for a,s in L];C=[sum(1<<j for j,(b,v)in enumerate(L)if (a&b).bit_count()<=1)for a,u in L]
 @lru_cache(None)
 def more(H,i):
  for v in Hm[i]:
   H=mm.plus(H,v)
   if len(H)>=dim:break
  return H
 T=set()
 def rec(R,H,Z,w):
  if w>=10:T.add(tuple(sorted(set(v for i in Z for v in L[i][1]))));return
  if sum(W[i]for i in range(len(L))if R>>i&1)<10-w:return
  while R:
   a=R&-R;R^=a;i=a.bit_length()-1;H1=more(H,i)
   if len(H1)<dim:rec(R&C[i],H1,Z+(i,),w+W[i])
 rec((1<<len(L))-1,(),(),0);G=set()
 for t in T:
  rr=[tuple(zip(v[::2],v[1::2]))for v in t];ii,q=ref(rr);rank=len(ii)
  if rank<dim:G.add(tuple(tuple(z)for z in q[:rank]))
 out=[[[[str(a),str(b)]for a,b in v]for v in u]for u in sorted(G)];(d/(m+'_flats.json')).write_text(json.dumps(out,separators=(',',':'))+'\n');print('D',D,'true ambient',dim,'valid overlaid large source menus',len(L),'terminal distinct exact stacks',len(T),'isolated/linear/higher real beta dimensions',Counter(dim-len(u)for u in G),flush=True);return G
if __name__=='__main__':
 from native_four_defect_orbits import get
 D=[d for d,v,t in get()];idx=int(sys.argv[1])if len(sys.argv)>1 else 0;sh=int(sys.argv[2])if len(sys.argv)>2 else 1
 for d in D[idx::sh]:go(d)
