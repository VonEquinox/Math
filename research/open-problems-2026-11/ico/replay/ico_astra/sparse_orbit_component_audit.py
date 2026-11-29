from adaptive_full import get_components
from near_symmetric_support import E
from mid_group_chains import row
from even_rank_one import G,here
from pathlib import Path
import sys
def report(files):
 I={e:x for x,e in enumerate(E)};r0=(0,1);r1=(24,2);p=sorted({tuple(sorted((I[g[0],g[33]],I[g[24],g[34]])))for g in G});assert len(p)==120
 for file in files:
  ss=get_components(Path(file),1500);d=[]
  for r in ss:
   a=[row(b)for b in r];m=[sum(1<<l for l,(h,b)in enumerate(zip(a,r))if h>>i&1 and b>>j&1)for i,j in E];assert all(m);d.append(sum((m[e]|m[f]).bit_count()<2 for e,f in p))
  print(Path(file).stem,len(ss),'min max conflicts orbit130',min(d),max(d),flush=True)
if __name__=='__main__':report(sys.argv[1:])
