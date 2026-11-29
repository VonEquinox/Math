"""Real 156 double-unit columns; try each discrete shape budget, not used to certify NO."""
from pathlib import Path
from collections import Counter
from itertools import permutations
import numpy as np,json,sys
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
p=Path(__file__).resolve().parent;G=[];profiles=[]
for l in (p/'pair-double-orbits.txt').read_text().splitlines():
 v=l.split()
 if v[0]=='G':
  c=tuple(map(int,v[3:10]));cc=sorted(set(a+b for a in permutations(c[:2])for b in permutations(c[2:])));assert int(v[1])==len(cc);G.append(cc)
 else:profiles.append((np.array(list(map(int,v[1:10]))),list(map(int,v[11:]))))
V=[s for s in range(64)if s not in(0,3)];R=[c for g in G for c in g];assert len(R)==156;T=np.array([h for h,g in enumerate(G)for c in g]);S=np.array([[(s>>i)&1 for i in range(6)]for s in V]);A=(S@np.array(R)[:,:6].T==1).astype(int);e=np.eye(9,dtype=int)[T].T;Q=np.vstack([A,e]);rng=np.random.default_rng(61239);rng.shuffle(profiles);secs=float(sys.argv[1]);count=0
for n,E in profiles:
 count+=1;ids=np.flatnonzero(n[T]);H=Q[:,ids];lb=np.r_[[11]*62,n];ub=np.r_[[27]*62,n];rl=milp(rng.random(len(ids))*1e-8,integrality=np.ones(len(ids)),bounds=Bounds(0,n[T[ids]]),constraints=LinearConstraint(csc_matrix(H),lb,ub),options={'time_limit':secs})
 print(count,n.tolist(),rl.status,rl.x is not None,flush=True)
 if rl.x is not None:
  x=np.rint(rl.x).astype(int);assert (H@x>=lb).all()and(H@x<=ub).all();rows=[R[i]for i,z in zip(ids,x)for _ in range(z)];hits=[sum(sum(c[j]for j in range(6)if s>>j&1)==1 for c in rows)for s in range(64)]
  assert len(rows)==27 and hits[0]==hits[3]==0 and min(hits[s]for s in V)>=11
  print('TRUE',Counter(hits),flush=True);(p/'pair-hole-27-witness.json').write_text(json.dumps(dict(hole=3,rows=rows,hits=hits)));break
