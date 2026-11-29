"""Filtered native Q-extreme incidence charts in a single extra projected-left height. True 10 compulsory E sources + required native apex(s) from actual P0 face-cover budget. A lower cap of force−direct is conservative when some direct source is redundant or not on a true vertex."""
from pathlib import Path
from itertools import combinations
import subprocess,sys,json
p=Path(__file__).resolve().parent;t=p/'nativeGraph/cal2';Q=json.load((t/'leftCoreProof.json').open());Ap=set(Q['missing']);F=set(range(12))-Ap;L=[(2,7,0,1),(2,7,0,2),(3,4,2,1),(3,4,2,2)];n,m,d,b=L[int(sys.argv[1])];sel=k=10+b-d;sets=sorted({sum(1<<i for i in M)for A in combinations(Ap,b)for M in combinations(sorted(F|set(A)),k)});run=0;ct=0;out=t/f'leftSmall{n}{m}_{b}.dat'
with out.open('w')as f:
 for mask in sets:
  s=subprocess.run(['/tmp/ico9sixpure/leftCoreGrids',t/'leftCoreCycles.dat',str(n),str(m),str(mask)],capture_output=True,text=True,check=True).stdout.splitlines();a=[u for u in s if u.startswith('assignment ')];ct+=len(a);run+=bool(a)
  for u in a:print(mask,u,file=f)
print('left source p q direct',n,m,d,'actual required apexes',b,'required pair hits',k,'complete candidate target subsets',len(sets),'survive subsets',run,'assignment orbits-before-relabel count',ct,flush=True)
