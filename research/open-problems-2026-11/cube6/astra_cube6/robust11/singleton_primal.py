"""Search only for an actual 27-plane witness when a high-weight singleton is weakened to 10. Failure has no proof status."""
from pathlib import Path
import sys,itertools,collections,json,os
import numpy as np
from scipy.optimize import Bounds,LinearConstraint,milp
P=Path(__file__).resolve().parent;V=[v for v in range(1,128)if v.bit_count()<=3];A=[]
for ln in(P.parents[1]/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
 d,*a,m=map(int,ln.split());ax=tuple(sorted(a+[2*d-sum(a)]));
 if(d,ax) not in A:A.append((d,ax))
planes={}
for d,a in A:
 hh=lambda v,y:sum(y[i]for i in range(7)if v>>i&1)==d
 if sum((10,2,1)[v.bit_count()-1]for v in V if hh(v,a))<47:continue
 for q in set(itertools.permutations(a)):planes[d,q]=tuple(i for i,v in enumerate(V)if hh(v,q))
keys=list(planes);idx={k:i for i,k in enumerate(keys)};C=np.zeros((64,len(keys)),dtype=np.int16);C[63]=1
for j,k in enumerate(keys):C[list(planes[k]),j]=1
L=np.array([10 if v==1 else 11 for v in V]+[27]);U=np.array([np.inf]*63+[27]);
S=[(0,2,3,4,5,6,1),(0,2,3,1,5,6,4),(0,2,3,1,4,5,6),(0,2,1,4,3,6,5),(0,2,1,4,3,5,6),(0,2,1,3,4,5,6),(0,2,3,4,5,1,6),(0,2,3,4,1,5,6),tuple(range(7))]
for z in map(int,sys.argv[1:]or range(9)):
 perm=S[z];gg=[];seen=set()
 for j,k in enumerate(keys):
  if j in seen:continue
  orbit=[];d,a=k
  while (i:=idx[d,a])not in seen:orbit.append(i);seen.add(i);a=tuple(a[t]for t in perm)
  gg.append(orbit)
 D=np.column_stack([C[:,g].sum(axis=1)for g in gg]);res=milp(np.zeros(len(gg)),integrality=np.ones(len(gg)),bounds=Bounds(0,27),constraints=LinearConstraint(D,L,U),options={'time_limit':15,'mip_rel_gap':0});print('subgroup seed',perm,'cols',len(gg),'status',res.status,flush=True)
 if res.x is not None:
  xx=np.rint(res.x).astype(int);val=D@xx
  if val[-1]!=27 or not np.all(val[:63]>=L[:63]):continue
  wit=[(keys[j],int(x))for q,x in zip(gg,xx)for j in q if x];(P/'singleton-near-witness.json').write_text(json.dumps(wit));print('TRUE EXACT WITNESS',collections.Counter(val[:63]),wit,flush=True);break
