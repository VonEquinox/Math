"""A conditional original-root price: on designated cut edges forbid every MAXIMAL physical one-fold source.
An eight-cut system may be fully maximalized; for this normalization, actual branch silence is precisely the
absence of the listed (-1,1,1,1) maximal 48-point traces. Inclusion in one is the same as equality at maximality.
A feasibility inference is never made from an LP failing to separate.
"""
from pathlib import Path
from itertools import combinations
import sys,json,shutil
from seven19_seed_price_replay import E,CUT,cube,oracle
from seven19_grid_twofold_checker import maskclass
def silent(g,W):
 G=[e for j,e in enumerate(E)if g>>j&1];assert len(G)==8;S=[e for j,e in enumerate(G)if W>>j&1];a=set()
 for n in range(8):
  for P in combinations([v for v in range(8)if v!=n],3):
   if not any(tuple(sorted((n,p)))in S for p in P):continue
   c=[0]*8;c[n]=-1
   for p in P:c[p]=1
   h=sum(1<<s for s in range(1,128)if sum(c[i]for i in range(7)if s>>i&1)==1);a.add(cube^h)
 return a
def go(mode,work,*jobs):
 import seven19_twofold_sparse_dual as D
 import seven19_grid_twofold_checker as C
 import seven19_seed_price_replay as R
 z=Path(work);z.mkdir(exist_ok=True,parents=True);p=z/'jobs';p.mkdir(exist_ok=True)
 if mode=='solve':H=D.high(24)-set(CUT.values());T=sorted({a for rr in D.signatures().values()for a in rr})
 for spec in jobs:
  g,w=[int(q,0)for q in spec.split(':')];s=z/(f'{g}-{w}.json');i=p/(f'{g}-{w}');F=silent(g,w)
  if mode=='solve':
   D.oracle=lambda B,G:oracle(B,G)|F
   if not s.exists() and D.once(g,[],i,H,T):shutil.copyfile(i/'cert',s)
   print('conditional normalized silent lower bound',g,w,s.is_file(),flush=True)
  else:
   G=[e for j,e in enumerate(E)if g>>j&1];Fs=set()
   from seven19_expand_twofold import extreme
   from seven19_grid_twofold_checker import maximal_sources
   for j,e in enumerate(G):
    if w>>j&1:Fs.update(cube^v for v in maximal_sources(cube^CUT[e]) if v not in CUT.values()and extreme(v))
   assert Fs==F
   C.oracle=R.oracle=lambda B,G:oracle(B,G)|Fs;C.check(s,z/'native'/str(g));print('PASS absent-source normalized branch',g,w,len(F),flush=True)
if __name__=='__main__':go(*sys.argv[1:])
