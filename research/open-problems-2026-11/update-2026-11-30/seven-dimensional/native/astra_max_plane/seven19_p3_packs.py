"""Disjoint fixed-type branches for p=3 after exact fourth-, sixth-, eighth-order Walsh filters. Includes all native real rows of each selected signature and direct folded necessary conditions; nonnegative weights are for pricing only."""
from pathlib import Path
from itertools import permutations,combinations
from functools import cache
import numpy as np,sys
from seven19_layers import signatures,W,N as Ns
from seven19_graph_transfer import forbidden_fold
from seven19_double_fold import c5
P=Path(__file__).parent;E=list(combinations(range(8),2));X=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);ly=np.array([min(s.bit_count(),8-s.bit_count())for s in range(1,128)])-1
def make(g,tbl,pf,folder):
 H=signatures();I=[tuple(map(int,l.split()[:4]))for l in Path(tbl).read_text().splitlines()];folds=forbidden_fold(g);ed=[e for i,e in enumerate(E)if g>>i&1];t=19-len(ed);r=np.maximum(0,7-sum(X[:,i]+X[:,j]==1 for i,j in ed));y=np.array(W,dtype=np.int64)[ly]
 @cache
 def cols(n):
  S=[]
  for v in H[I[n]]:
   d,*a=v
   for u in set(permutations(a)):
    h=X@u==d;m=sum(1<<s for s,x in enumerate(h,1)if x)
    if not all(m&z for z in folds):continue
    c=c5((d,*u),ed)
    if 2 in c:continue
    S.append(((d,*u),np.packbits(np.r_[False,h],bitorder='little'),c))
  return sorted(S,key=lambda w:w[0])
 out=Path(folder);out.mkdir(exist_ok=True,parents=True)
 for j,line in enumerate(Path(pf).read_text().splitlines()):
  a,b=line.split('|');C=[tuple(map(int,s.split(':')))for s in b.split()];quota=[c for i,c in C];V=[];B=[];typ=[];force=[]
  for k,(i,c) in enumerate(C):
   for v,h,fc in cols(i):V.append(v);B.append(h);typ.append(k);force.append(fc)
  if set(typ)!=set(range(len(C))):print(g,j,'emptytype',flush=True);continue
  # Use graph name in output path but profile has own folder.
  sg=out/f'type{j:02d}';sg.mkdir(exist_ok=True);np.savez_compressed(sg/f'g{g}.npz',v=np.array(V,dtype='int16'),bits=np.array(B,dtype=np.uint8),weights=y.reshape(1,-1),remainder=t,req=r,complete=True,types=np.array(typ,dtype=np.uint8),quota=np.array(quota),excess=np.array(list(map(int,a.split()))),force5=np.array(force,dtype=np.int8))
 print('ready',g,flush=True)
if __name__=='__main__':make(int(sys.argv[1]),*sys.argv[2:])
