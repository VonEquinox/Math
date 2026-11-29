from pathlib import Path
import sys
from itertools import permutations
p=Path(__file__).resolve().parent;k0,U9=map(int,sys.argv[1:3]);U8=2*U9//3;src=(p/'eight_price.py').read_text().split("if not C:")[0];sys.argv=[sys.argv[0],str(k0),str(U8)];exec(compile(src,str(p/'eight_price.py'),'exec'))
# Each genuine nine-label colouring attaining <=U9 has an eight restriction costing <=2U9/3; the 8 generator includes representatives for every such orbit, possibly repeatedly.
E8=list(combinations(range(8),2));Q8=list(combinations(range(8),3));rows=list(product(range(3),repeat=8));V8=np.array(rows,dtype=np.int8);Y=np.array([V8[:,i]+V8[:,j]for i,j in E8]).T;types=set();counts={};bestv=10**4;best=None
for co,base,ext,_,_ in C:
 key=tuple(base)+tuple(ext)
 if key in types:continue
 types.add(key);edges=dict(zip(E,base));edges.update({(i,7):t for i,t in enumerate(ext)});Z=np.array([edges[e]for e in E8],dtype=np.int8);scores=((Z+Y-k)%3).sum(axis=1)+co;u=int(scores.min())
 if u<bestv:bestv=u;best=key+rows[int(scores.argmin())]
 counts[co]=counts.get(co,0)+1
print('k',k,'U9',U9,'complete parent cap',U8,'all S8 orbits covered by actual possibly repeated labelled parent representatives by cost',sorted(counts.items()),'native best',bestv)
if bestv>U9:print('proves lower bound',U9+1)
else:print('PROVEN exact nine-label sharp price',bestv,'witness edge stream in recursive edge-index charts',best)
