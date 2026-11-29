"""Enumerate complete or near-complete Q-vertex hits in the only small left 4D-source grids. A candidate must pass all oriented native 4- and 6-cycle circuits. Each Q vertex not struck by a pair needs its own direct source. Exact global face bound N=12 or >=14 controls tight contact branches."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import subprocess
p=Path(__file__).resolve().parent;t=p/'nativeGraph/cal2';cases=[(3,3,9),(2,5,10),(2,6,11),(2,6,12)];U=[]
for n,m,k in cases:
 X=[];tot=0
 for I in combinations(range(12),k):
  mask=sum(1<<i for i in I);s=subprocess.run(['/tmp/ico9sixpure/leftCoreGrids',t/'leftCoreCycles.dat',str(n),str(m),str(mask)],capture_output=True,text=True,check=True).stdout.splitlines();
  for line in s:
   if line.startswith('assignment '):X.append((mask,line));tot+=int(s[-1].split()[-3])if False else 0
 print('actual twelve-Q extrema, required hit grid',n,m,'of',k,'complete target sets',len(list(combinations(range(12),k))),'surviving orderings',len(X),'different target subsets',len({j for j,l in X}),flush=True);U+=X
with(t/'leftCoreGrids.dat').open('w')as f:
 for j,l in U:print(j,l,file=f)
