from native_graph_k5_calibration_families import *
from residual_screen import matrix_rank
from collections import Counter
RR={m:matrix_rank(sub(m))for m in sorted(orbits)};rankraw={u:RR[m]for m,W in orbits.items()for u in W};maxflat=[]
for m,r in RR.items():
 if r!=3:continue
 if all(rankraw[m|(1<<j)]==4 for j in range(10)if not m>>j&1):maxflat.append(m)
print('available representative flats',[(m,m.bit_count(),len(orbits[m]))for m in maxflat],flush=True);E=[m for m in orbits if RR[m]<=3 and m.bit_count()<=4];print('rank-one possible E as mathematical necessary tags, 1<=size<=4 rank<=3',dict(Counter(m.bit_count()for m in E)),'raw',sum(len(orbits[m])for m in E),flush=True);(c/'eligible.json').write_text(json.dumps({'maxflat':maxflat,'eligible':sorted(E),'allranks':RR},separators=(',',':')))
