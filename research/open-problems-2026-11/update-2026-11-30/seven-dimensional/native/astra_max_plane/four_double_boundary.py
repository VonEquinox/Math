"""Very tight harmonic edge of the four-dimensional two-price frontier: native unit rows only with fixed marked true excess; accepted positive witness recounted at every original point."""
from four_truecuts import *
from itertools import combinations_with_replacement,combinations,permutations
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
import json,sys,os
def run(od):
 od=Path(od);od.mkdir(exist_ok=True,parents=True);seed=(-2,1,1,1,1);fn=lambda a:sum(1<<s for s in pts if sum(a[i]for i in range(5)if s>>i&1)==1)
 stars=set(map(fn,permutations(seed)));C0=sorted(cut+sum(neg,[])+list(stars));A=np.array([[(h>>v)&1 for h in C0]for v in pts]+[[1]*len(C0),[int(h in cut)for h in C0]]);F=csc_matrix(A);pair=lambda i,j:min(31^((1<<i)|(1<<j)),(1<<i)|(1<<j));print('three classes',len(C0),len(stars))
 for k,m,ets in [(10,21,[(pair(0,1),pair(0,1)),(pair(0,1),pair(0,2)),(pair(0,1),pair(2,3))]),(11,23,[(pair(0,1),)])]:
  for c in range((15*k+(2 if k==10 else 3)-6*m)//2+1,m+1):
   W=None
   for e in ets:
    d=np.array([k+e.count(v)for v in pts]+[m,c]);z=milp(np.zeros(len(C0)),integrality=np.ones(len(C0)),bounds=Bounds(0,np.full(len(C0),m)),constraints=LinearConstraint(F,d,d),options={'time_limit':10,'mip_rel_gap':0,'threads':1})
    if z.x is not None:
     x=np.rint(z.x).astype(int);assert min(x)>=0 and np.array_equal(A@x,d);W={h:int(v)for v,h in zip(x,C0)if v};break
   print(k,m,c,bool(W),flush=True)
   if W:(od/f'k{k}-m{m}-c{c}.json').write_text(json.dumps(W,separators=(',',':')));break
if __name__=='__main__':run(sys.argv[1])
