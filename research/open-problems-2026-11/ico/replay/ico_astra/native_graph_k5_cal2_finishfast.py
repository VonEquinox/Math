from native_graph_k5_cal2_generalweights import *
import time
L,sh,mo=map(int,sys.argv[1:]);qq=json.load((z/f'parts{L}.json').open());seen=set()
for cyc in range(6):
 oo=set()
 for f in t.glob(f'cal2P{L}fast_*.log'):
  for l in f.open():
   q=l.split()
   if len(q)>3 and q[0:2]==['FAST','OPEN']:oo.add(int(q[3]))
 for i in sorted(oo):
  if i%mo==sh and i not in seen and not(z/f'p{L}_{i}.json').exists():seen.add(i);solve(i,*qq[i])
 if cyc<5:time.sleep(8)
