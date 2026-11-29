"""When h=2, one crossing cut is forced. If the other through-row has original harmonic defect, all remaining away rows have original weight one; enumerate them as the 166 extra objects."""
from pathlib import Path
from itertools import permutations
from collections import defaultdict,Counter
import numpy as np,subprocess,gzip
p=Path(__file__).resolve().parent;src=(p/'crosscut_mixed_prepare.py').read_text();exec(src[:src.index('ds=[];spec={};')])
u0=(p/'cut-mixed-9-20.in').read_text().splitlines()
tar=defaultdict(list)
for d,c in sorted(ss):
 if 60-u@(x@c[:6]==d)>21:continue
 for a in sorted(set(permutations(c))):
  if tuple(a[3:])!=tuple(sorted(a[3:])):continue
  msk=(x@a[:6]==d);l,m=int(60-u@msk),int(60-v@msk)
  if not msk[3] or l==0 or l>21 or m>52:continue
  tar[21-l,52-m].append((d,a,add(base,sg(msk))))
for (a,b),Q in sorted(tar.items()):
 pref=p/f'h2-throughN-{a}-{b}';f=Path(str(pref)+'.in');f.write_text('\n'.join([' '.join(u0[0].split()[:2]+[str(len(Q))]),*u0[1:229],*[' '.join(map(str,(i,a,b,*R[2])))for i,R in enumerate(Q)]])+'\n')
 Path(str(pref)+'-targets.txt').write_text('\n'.join(str(R[:2])for R in Q)+'\n')
 with Path(str(pref)+'-run.log').open('w')as r,Path(str(pref)+'-ledger.log').open('w')as o:subprocess.run([str(p/'crosscut_batch_mitm'),str(f),str(pref)+'-surv.txt'],stdout=o,stderr=r,check=True)
 print(a,b,len(Q),Path(str(pref)+'-ledger.log').read_text().splitlines()[-1],flush=True)
print('ALL',len(tar),'exact weight classes',sum(map(len,tar.values())),'marked S4 tables',flush=True)
