from native_graph_k5_calibration_families import *
from residual_screen import matrix_rank
from collections import Counter
z=t/'cal2';rep={q:r for r,v in orbits.items()for q in v};ranks={k:matrix_rank(sub(k))for k in orbits};bounds={m:max((m.bit_count()if m.bit_count()<=6 else json.load((z/f'grp{m}.json').open())['lb']),ranks[m]+1,2)for m in orbits if m<1023};
for m in (125,335):bounds[m]=max(5,ranks[m]+1)
for m in range(1,1023):bounds[m]=bounds[rep[m]]
def rec(av,ls,budget,o):
 if not av:
  if len(ls)>=2:o.append(tuple(ls))
  return
 if budget<2 or len(ls)>=4:return
 first=av&-av;v=av
 while v:
  if v&first and v!=1023 and bounds[v]<=budget:rec(av^v,ls+[v],budget-bounds[v],o)
  v=(v-1)&av
Q=[];rec(1023,[],9,Q);print('remaining lower-explicit full10 direction partitions',len(Q),Counter(tuple(sorted((rep[v],bounds[v])for v in q))for q in Q));(z/'partition10.json').write_text(json.dumps(Q))
