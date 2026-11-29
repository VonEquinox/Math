from pathlib import Path
from collections import Counter
from math import prod
import sys
p=Path(sys.argv[1])
for e,k in [(3,1),(4,4),(5,9)]:
 b=0;D=Counter();S=set()
 for l in (p/f'cross_graph_{e}.log').read_text().splitlines():
  a=l.split()
  if a[0]=='BLOCK':
   h=int(a[1]);assert h==b;b+=1
  if a[0]=='KEEP':
   D[(int(a[1]),int(a[-2])+int(a[-1]))]+=1;S.add(h)
 assert b==k
 assert D==({}if e!=5 else {(4,2):38,(4,3):16,(3,3):15})
 if e==5:assert S=={1,3,5,6,8}
 print(f'graph rank {e}: {b} partition types; true graphic packet count {sum(D.values())}')
