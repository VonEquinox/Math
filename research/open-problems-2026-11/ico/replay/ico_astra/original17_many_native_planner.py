"""Direct support graphs with 17 vertices, z>=5 original vertices already present. Prefer 2x4 seed if possible; otherwise 2x3. Test only the bipartite marked cells determined by two-neighbor closing order, so any partial/open leaves stay explicitly alive."""
from original16_final_graphs import program
from pathlib import Path
from itertools import permutations,combinations
from collections import Counter
import inspect,os,sys,json
h=Path(__file__).resolve().parent;d=h/'original17_many_native'
def plans():
 ss=inspect.getsource(program).replace('def program(p,q,cols):','def p3(p,q,cols):').replace('X[b][i]],4)','X[b][i]],3)');aux={};exec(ss,program.__globals__,aux);p3=aux['p3'];Gs={3:[],4:[]};ss0={3:[],4:[]};costs=Counter();allrows=[]
 for f in sorted(d.glob('graph_*.dat')):
  z=int(f.name.split('_')[1])
  for loc,line in enumerate(f.read_text().splitlines()):
   p,q,*C=map(int,line.split());R=[sum(1<<j for j in range(q)if C[j]>>i&1)for i in range(p)]
   w=max((a&b).bit_count()for v in[C,R]for a,b in combinations(v,2));n=min(w,4);assert n in (3,4),(z,p,q,w)
   cp,(tr,st,rr,cc,rs,cs)=(program if n==4 else p3)(p,q,C);idx=len(Gs[n]);F=[[int(C[j]>>i&1)for j in range(q)]for i in range(p)];X=list(zip(*F))if tr else F;col=[sum(1<<i for i,u in enumerate(rs[:rr])if X[u][j])for j in cs[:cc]];G=[idx,p,q,len(st),*[u for pt in st for u in pt]];Gs[n].append(' '.join(map(str,G)));ss0[n].append(' '.join(map(str,[idx,rr,cc,*col])));costs[z,n,rr+cc==p+q]+=1;allrows.append((z,p,q,loc,n,idx,rr,cc))
  print('marking shapes/plans completed file',f.name,'cumulative high/short/fully-determined census',sorted(costs.items()),flush=True)
 for n in(3,4):
  (d/f'prog{n}.dat').write_text('\n'.join(Gs[n])+'\n');(d/f'adj{n}.dat').write_text('\n'.join(ss0[n])+'\n')
 (d/'catalog.json').write_text(json.dumps(allrows,separators=(',',':'))+'\n')
def seed3():
 from original16_direct_geometry import build
 s=inspect.getsource(build).replace('combinations(sorted(f.items()),4)','combinations(sorted(f.items()),3)').replace('assert len(S)==22230;','assert len(S)==10540;').replace('assert len(R)==4824;','assert len(R)>0;').replace("(where/'maps')","(where/'maps3')").replace("(where/'seeds')","(where/'seeds3')")
 aux={};exec(s,build.__globals__,aux);aux['build'](d)
if __name__=='__main__':
 if '--seeds'in sys.argv:seed3()
 else:plans()
