from pathlib import Path
import json,itertools
p=Path(__file__).resolve().parent;charts=[]
def remask(mask,g):
 out=0
 for x in range(1,32):
  if not mask>>(x-1)&1:continue
  gx=sum(1<<g[i] for i in range(6) if x>>i&1)
  if gx>>5:gx^=63
  out|=1<<(gx-1)
 return out
for fn in sorted((p.parents[1]/'astra_clifton4').glob('enum5g[0-9][0-9].json')):
 t=json.loads(fn.read_text());cut=[sum(1<<(x-1) for x in range(1,32) if ((x>>i)^(x>>j))&1) for i,j in t['graph_edges']]
 for pl in t['solutions']:
  m=cut+pl;assert len(m)==10 and min(sum(h>>(x-1)&1 for h in m) for x in range(1,32))==4
  for z in range(6):
   g=list(range(6));g[z],g[5]=g[5],g[z];charts.append(tuple(remask(h,g) for h in m))
assert len(charts)==318
(p/'all318.txt').write_text(''.join(' '.join(map(str,s))+'\n' for s in charts))
