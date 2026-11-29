"""Exact two-defect cases with neither weak point a singleton. All genuine sheets forced unit by harmonic slack."""
from itertools import permutations,combinations_with_replacement
from pathlib import Path
import sys,subprocess as sp,collections,os
p=Path(__file__).resolve().parent;o=Path(sys.argv[1]).resolve();o.mkdir(exist_ok=True)
A=[s for s in range(128)if s.bit_count()in(2,3)];G=[{s:sum(1<<g[i]for i in range(7)if s>>i&1)for s in A}for g in permutations(range(7))]
U=set(combinations_with_replacement(A,2));R=[]
while U:
 a,b=min(U);ob={tuple(sorted((g[a],g[b])))for g in G};assert ob<=U;U-=ob;R.append((a,b,len(ob)))
print('two nonsingle negative mark orbits',R,'labelled pairs',sum(r for a,b,r in R),flush=True)
for a,b,r in sorted(R,key=lambda t:sum((10,2,1)[s.bit_count()-1]for s in t[:2])):
 L=3+sum((10,2,1)[s.bit_count()-1]for s in (a,b))
 for B in range(L//2+1):
  pref=o/f'{a}-{b}-b{B}'
  with open(str(pref)+'.log','w')as f,open(str(pref)+'-progress.log','w')as e:
   sp.run([str(p/os.environ.get('EULER_TWO_BIN','two_budget')),str(a),str(b),str(B),str(pref)],stdout=f,stderr=e,check=True)
  with open(str(pref)+'-low.log','w')as f:sp.run([str(p.parent/'lower_exact'),str(pref)+'-lower.in'],stdout=f,check=True)
  if 'SAT 'in Path(str(pref)+'-low.log').read_text():
   print('CANDIDATE lower native must decode',pref,flush=True);quit()
  print(a,b,B,Path(str(pref)+'.log').read_text().strip().split('canonical targets')[-1],Path(str(pref)+'-low.log').read_text().strip().splitlines()[-1],flush=True)
 print('closed all b',a,b,r,flush=True)
print('COMPLETED all non-singleton negative mark pairs',len(R),flush=True)
