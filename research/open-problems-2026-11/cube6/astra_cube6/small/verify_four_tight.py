"""Geometrical protection: four affinely independent tight points of every plane.
Proof verification in mod 257 (all ambient minors < 257 by Hadamard)."""
from all_realisable_four import build,C
from collections import Counter
from pathlib import Path
import sys
with open(sys.argv[1]) as f:
 n=int(next(f));cnt=Counter();vis=0
 for l in f:
  a=list(map(int,l.split()));assert len(a)==15 and all(x in C for x in a);hc=[sum(h>>i&1 for h in a) for i in range(15)];assert min(hc)>=7;tight=sum(1<<i for i,t in enumerate(hc) if t==7)
  for h in a:
   z=h&tight;basis=[]
   for i in range(15):
    if z>>i&1 and build(basis+[i]) is not None:basis.append(i)
   assert len(basis)==4;cnt[z.bit_count()]+=1;vis+=1
 assert (n,vis)==(1004,15060)
 print('PASS 15,060 geometric affine-rank-4 witnesses; tight-point cardinalities',sorted(cnt.items()))
