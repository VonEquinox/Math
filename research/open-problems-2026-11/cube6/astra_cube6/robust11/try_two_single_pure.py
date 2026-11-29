"""Pure unit, exactly the specified signed singleton marks, no positive singleton. Each completed B is exhaustive, not other models."""
from pathlib import Path
import subprocess as sp,sys,os
P=Path(__file__).resolve().parent; kind=sys.argv[1];qs={'mixed':[(1,3),(1,6),(1,7),(1,14)],'single-single':[(1,1),(1,2)]}[kind];out=P/('two-'+kind);out.mkdir(exist_ok=True)
by=[]
for a,b in qs:
 L=3+10+(10,2,1)[b.bit_count()-1]
 for B in range(L//2+1):
  C=L-2*B;weight=max(B,C,len(qs));rough=(min(B,C)*2+max(B,C)*.4)
  by.append((rough,B,a,b))
for _,B,a,b in sorted(by):
 pref=out/f'{a}-{b}-b{B}'
 if Path(str(pref)+'-low.log').exists():continue
 with open(str(pref)+'.log','w')as f,open(str(pref)+'-progress.log','w')as e:sp.run([str(P/'two_budget'),str(a),str(b),str(B),str(pref)],stdout=f,stderr=e,check=True)
 with open(str(pref)+'-low.log','w')as f:sp.run([str(P.parent/'lower_exact'),str(pref)+'-lower.in'],stdout=f,check=True)
 q=Path(str(pref)+'-low.log').read_text()
 print(a,b,B,Path(str(pref)+'.log').read_text().strip().split('canonical targets')[-1],q.splitlines()[-1],flush=True)
 if 'SAT 'in q:
  print('CANDIDATE native lower',pref,flush=True);break
