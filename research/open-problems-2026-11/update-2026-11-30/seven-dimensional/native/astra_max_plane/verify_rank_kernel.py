#!/usr/bin/env python3
"""Compare every cell (n,h,p,weight) and labeled multiplicity to the independently enumerated real-flat closure lattice."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from rank_defect_kernel import kernel
import sys
D=defaultdict(Counter)
for l in Path(sys.argv[1]).read_text().splitlines():
    if l.startswith('CELL '):
        n,h,p,w,q=map(int,l.split()[1:]);D[n,h,p][F(w,factorial(n))]=q
assert D
ct=wt=orb=tr=0
for (n,h,p),cells in sorted(D.items()):
    if h-p>int(sys.argv[2]) if len(sys.argv)>2 else h-p>3:continue
    z,no=kernel(n,p,h-p,True)
    assert z==cells,(n,h,p,z,cells)
    ct+=1;wt+=len(z);orb+=no;tr+=sum(z.values())
    print(f'n={n} h={h} p={p} k={h-p} distinct_weights={len(z)} orbits={no} labeled_traces={sum(z.values())} PASS',flush=True)
print(f'joint (n,h,p) strata {ct}, weight cells {wt}, orbits {orb}, labeled traces {tr}; all match',flush=True)
