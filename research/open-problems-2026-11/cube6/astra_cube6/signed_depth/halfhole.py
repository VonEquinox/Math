"""Look for actual saturation holes of multiplier r, not merely arbitrary signed vectors.
Use Az=r(k1+e), z,e nonnegative integral. Only a successful raw coordinate certificate is used.
"""
from pathlib import Path
import sys,itertools,json,warnings,argparse,os
P=Path(__file__).resolve().parent;Q=P.parent;sys.path.insert(0,str(Q.parent/'astra_max_plane'))
from search_other_residues import B,S,A,weights,groupgens,orbit
import numpy as np
from scipy.sparse import csc_matrix
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore',message='Unrecognized options detected')
ap=argparse.ArgumentParser();ap.add_argument('ks',nargs='+',type=int);ap.add_argument('--r',type=int,default=2);ap.add_argument('--limit',type=float,default=1.5);ap.add_argument('--maxcol',type=int,default=170);o=ap.parse_args()
harm=lambda k:(49*k+19)//20
r=o.r;seen=set();systems=[]
for gr,gs in groupgens():
 ro=orbit(S,gs,lambda s,g:tuple(sorted(g[i]for i in s)));co=orbit(B,gs,lambda v,g:tuple(v[i]for i in g));fo=tuple(tuple(sorted(q))for q in co)
 if fo in seen or len(co)>o.maxcol:continue
 seen.add(fo);rs=[j[0]for j in ro];num=np.array(list(map(len,co)));n=np.stack([A[rs][:,q].sum(1)for q in co],1);w=np.array([len(q)*weights[q[0]]for q in ro])
 systems.append((len(co),gr,n,co,num,w))
for _,gr,m,co,num,w in sorted(systems,key=lambda p:p[0]):
 pending=[k for k in o.ks if not (P/f'hole{k}_posx{r}.json').exists()]
 if not pending:break
 print('group',gr,len(co),pending,flush=True)
 for k in pending:
  h=harm(k);sl=60*h-147*k
  if not any(w<=sl):continue
  p=np.block([[m,-r*np.eye(len(w),dtype=int)],[num[None,:],np.zeros((1,len(w)),dtype=int)]])
  rhs=[r*k]*len(w)+[r*h]
  z=milp(np.zeros(p.shape[1]),bounds=Bounds(0,np.r_[r*h//num,sl//w]),integrality=np.ones(p.shape[1]),constraints=LinearConstraint(csc_matrix(p),rhs,rhs),options={'time_limit':o.limit,'mip_rel_gap':0.,'threads':1})
  if z.x is None:continue
  x=np.rint(z.x[:len(co)]).astype(int);dd={''.join(map(str,B[j])):int(n) for aa,n in zip(co,x)if n for j in aa}
  assert sum(dd.values())==r*h
  ys=[sum(n for b,n in dd.items()if sum(1-int(b[i])for i in range(6)if v>>i&1)==1)for v in range(64)]
  assert ys[0]==0 and min(ys[1:])>=r*k and all(n%r==0 for n in ys);path=P/f'hole{k}_posx{r}.json';path.write_text(json.dumps(dd,sort_keys=True)+'\n')
  print('HOLE',k,r,gr,len(dd),sorted(set(ys[1:])),flush=True)
