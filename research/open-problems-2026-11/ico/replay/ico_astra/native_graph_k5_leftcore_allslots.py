from pathlib import Path
from itertools import combinations
import subprocess,gzip,sys,json
p=Path(__file__).resolve().parent;t=p/'nativeGraph/cal2';Q=json.load((t/'leftCoreProof.json').open());ap=set(Q['missing']);group=sorted(set(range(12))-ap);n,m=map(int,sys.argv[1:]);d=9-n-m
for direct in range(d+1):
 k=10-direct;N=0;tot=0
 with gzip.open(t/f'allSlotsE{n}{m}_{k}.dat.gz','wt',compresslevel=3)as f:
  for v in combinations(group,k):
   mask=sum(1<<j for j in v);pr=subprocess.Popen(['/tmp/ico9sixpure/allSlots',t/'leftCoreCycles.dat',str(n),str(m),str(mask),t/'leftMarkCell.dat'],stdout=subprocess.PIPE,text=True);last=0
   for line in pr.stdout:
    if line.startswith('assignment '):f.write(str(mask)+' '+line);last+=1
   assert not pr.wait();tot+=last;N+=1
 print('native E compatible profiles at p q dir',n,m,direct,'exact target subsets',N,'surviving marked source ordered assignments',tot,flush=True)
