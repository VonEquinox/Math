"""Can a 5D 17/7 cover preserve C6 avoiding all three diameter cuts? Enumerate every eligible augmented cut multiset, with geometry/cost lower bounds, and test 5D native rows. Non-negative results are validated natively; untested sets not excluded."""
from itertools import product,combinations,permutations
from pathlib import Path
import numpy as np,json,sys,subprocess
from collections import Counter
from five17_graph_support_catalog import F,P
cy=tuple(sorted(tuple(sorted((i,(i+1)%6)))for i in range(6)));sh=tuple(sorted(tuple(sorted((i,(i+2)%6)))for i in range(6)));dd=tuple(sorted(set(F)-set(cy)-set(sh)))
def all0():
 aut=[p for p in permutations(range(6))if{tuple(sorted((p[i],p[j])))for i,j in cy}==set(cy)];T=np.array([[F.index(tuple(sorted((p[i],p[j]))))for i,j in F]for p in aut]);cuts=np.array([[F.index(e)in [F.index(z)for z in cy]for e in F]])[0];masks=[];r=[];b=[1]
 def go(i):
  if i==6:
   n=len(b)-1
   if n not in (1,2,3,4):return
   masks.append([int(any(z>>i&1 and z>>j&1 for z in b))for i,j in F]);r.append(17-[0,7,11,13,15][n]);return
  for j in range(len(b)):b[j]|=1<<i;go(i+1);b[j]^=1<<i
  b.append(1<<i);go(i+1);b.pop()
 go(1);D=np.array(masks);rng=np.array(r);I=[F.index(z)for z in cy];J=[F.index(z)for z in sh];Q={};allb=np.array(list(product(range(3),repeat=6)));X=np.zeros((len(allb),15),dtype=int);X[:,J]=allb
 for a in product(range(1,3),repeat=6):
  X[:,I]=a;jj=np.flatnonzero((X@D.T<=rng).all(axis=1))
  for j in jj:
   v=X[j]
   if sum(v)<=7 or not np.any(v[J]):continue
   k=min(tuple(q)for q in v[T]);Q[k]=1
 return sorted(Q,key=lambda x:(sum(x),x))
if __name__=='__main__':
 R=all0();print('NO-DIAM independent rooted multigraph candidates',len(R),Counter(map(sum,R)),flush=True);dr=Path(sys.argv[1]);dr.mkdir(exist_ok=True,parents=True);(dr/'multis.json').write_text(json.dumps(R,default=int,separators=(',',':')))
 for j,s in enumerate(R):
  gg=','.join(''.join(map(str,e))for e,q in zip(F,s)for _ in range(q));o=dr/f'm{j}';o.mkdir(exist_ok=True);print(j,sum(s),gg,flush=True);subprocess.run([sys.executable,P/'five17_cycle_typed.py','G'+gg,o,sys.argv[2]],stdout=(o/'log').open('w'));st=Counter(json.load(open(f))['st']for f in o.glob('case*.json'));print(j,dict(st),flush=True)
  if st['yes']:break
