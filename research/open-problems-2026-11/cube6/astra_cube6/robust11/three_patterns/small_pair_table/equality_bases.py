from pathlib import Path
from scipy.optimize import milp,Bounds,LinearConstraint,linprog
from itertools import permutations
from collections import Counter
import numpy as np,json
p=Path(__file__).resolve().parent;exec((p/'saturated_capacity.py').read_text().split('c=Counter()')[0])
p=Path(__file__).resolve().parent
O=[];ords=[]
for d,c,e in S:
 if sum(c[:2])==d:continue
 R=[aa+bb for aa in sorted(set(permutations(c[:2]))) for bb in sorted(set(permutations(c[2:])))];L=[sum(sum(t[i]for i in range(7)if v[0]>>i&1)==d for t in R)for v in V];O.append((d,R,L,e));ords.append(len(R));print(len(R),'cut',e,'inc',L,'d',d,c)
X=np.array([o[2]for o in O],int).T
one=np.ones(7);W=np.array(ords);print('LP minimum/maximum m/k in saturated cone',(L:=linprog(W,A_eq=X,b_eq=one)).fun,-linprog(-W,A_eq=X,b_eq=one).fun)
for kk in [10,20,30,40,50,60,120]:
 for sign in (1,-1):
  r=milp(sign*W,integrality=np.ones(len(O)),bounds=Bounds(0,kk),constraints=LinearConstraint(X,kk,kk)); 
  if r.x is None: print('all-orbits integer none',kk,sign);continue
  a=np.rint(r.x).astype(int);assert np.all(X@a==kk);cs=[(d,t)for y,(d,R,l,e)in zip(a,O)for _ in range(y)for t in R];h=[sum(sum(c[i]for i in range(6)if v>>i&1)==d for d,c in cs)for v in range(64)];assert all(z==(0 if i in(0,3)else kk)for i,z in enumerate(h));print('native orbit equality',kk,len(cs),sign,a,flush=True)
  (p/f'cut-equality-{kk}-{len(cs)}.json').write_text(json.dumps(dict(k=kk,m=len(cs),counts=a.tolist(),orbits=[(d,R[0],len(R),z)for y,(d,R,l,e)in zip(a,O)if(z:=int(y))]),separators=(',',':')))
