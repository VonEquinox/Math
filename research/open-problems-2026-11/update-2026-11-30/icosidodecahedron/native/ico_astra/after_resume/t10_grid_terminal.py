"""Check actual whole physical row-zero rectangles in a grid of pair sums.
Shared endpoint identified by exact slope-stratum envelope. Unknown slots
(one-use or irrelevant) impose neither a zero nor a positivity."""
from itertools import permutations
from collections import Counter
from pathlib import Path
from functools import lru_cache
import json
P=Path(__file__).resolve().parent
U=(1<<32)-1
@lru_cache(None)
def orders(zz,p,q):
 if len(zz)>p*q:return ()
 zz=tuple(zz)+(-1,)*(p*q-len(zz));out=[]
 for h in set(permutations(zz)):
  if h[0]!=min(h):continue # permute both row/col to place a minimum top-left
  X=[0]*p;Y=[0]*q
  for z,g in enumerate(h):
   if g>=0:i,j=divmod(z,q);X[i]|=g;Y[j]|=g
  if all(g<0 or not ((X[i]&Y[j])&~g) for z,g in enumerate(h)for i,j in [divmod(z,q)]):
   out.append(h)
 return tuple(out)
def main():
 a=json.loads((P/'rank5_all_real_graphs.json').read_text())
 b=json.loads((P/'rank5_all_real_graph_zeros.json').read_text())
 g={}
 for e,Z,d in b:g.setdefault(tuple(map(tuple,e)),[]).append((Z,d))
 C=Counter();L=[]
 for r in json.loads((P/'t10_graph44_cases.json').read_text()):
  ig,v,a0,b0,j,La,Lb=r;e,met=a[ig];good=False
  for Z,md in g[tuple(map(tuple,e))]:
   C['total raw variants']+=1
   fa=[(aa,d)for aa,d in La if orders(tuple(sorted(Z[k]for k in aa if k!=v)),2,2)]
   fb=[(bb,d)for bb,d in Lb if orders(tuple(sorted(Z[k]for k in bb if k!=v)),2,2)]
   if fa and fb:good=True;L.append((ig,v,a0,b0,j,fa,fb,Z,md))
  C['passing physical marks']+=good
 print('physical true rectangular zero necessity (4,4,1)',dict(C),'trace records',len(L),flush=True)
 (P/'t10_44_true_grid.json').write_text(json.dumps(L,separators=(',',':'))+'\n')
if __name__=='__main__':main()
