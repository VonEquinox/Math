"""Actually disturbed faces on a seven-dimensional right shore. Partition by the nonzero kernel direction in its true 2D defect plane. Target symmetry only. Budgets allow external directions and arbitrary calibration, preventing assuming residual faces actually disturbed. Enumerate all source allocations that survive proven row-group lower bounds."""
from native_graph_k5_cal2_partition_atlas import *
from itertools import combinations
QF=int(sys.argv[1]);opt={i:v for i,v in orbits.items()if i.bit_count()==QF};perm={tuple(sum(1<<row[j]for j in range(10)if M>>j&1)for M in range(1024))for row in __import__('native_graph_k5_calibration_families').G};Q=[]
for E in sorted(opt):
 stabil=[m for m in perm if m[E]==E];V=[];rec(E,[],9,V);rep0={min(tuple(sorted(m[x]for x in g))for m in stabil)for g in V};
 def assign(last,w,prefix):
  if not last:yield tuple(prefix+[w]);return
  l=last[0]
  for k in range(l,w-sum(last[1:])+1):yield from assign(last[1:],w-k,prefix+[k])
 for R in sorted(rep0):
  for b in assign([bounds[x]for x in R],9,[]):
   q=tuple(sorted(zip(R,b[:-1])));j=min(tuple(sorted((g[x],n)for x,n in q))for g in stabil if tuple(sorted(g[x]for x in R))==R)
   if q==j:Q.append((E,R,b))
 print('genuine E orbit',E,'size',len(opt[E]),'partitions raw',len(V),'target-classes',len(rep0),flush=True)
print('all native direction groups and actual nine-slot budget allocations',len(Q),flush=True);(z/f'parts{QF}.json').write_text(json.dumps(Q,separators=(',',':')))
