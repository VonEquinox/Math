from pathlib import Path
from itertools import combinations
import subprocess
p=Path(__file__).resolve().parent;t=p/'nativeGraph/cal2';
for j in (11,12):
 with(t/f'leftHit34_{j}.dat').open('w')as f:
  k=0
  for J in combinations(range(12),j):
   m=sum(1<<i for i in J);s=subprocess.run(['/tmp/ico9sixpure/leftCoreGrids',t/'leftCoreCycles.dat','3','4',str(m)],capture_output=True,text=True,check=True).stdout.splitlines();
   for l in s:
    if l.startswith('assignment '):print(m,l,file=f);k+=1
 print('actual projective early',3,4,j,k,flush=True)
