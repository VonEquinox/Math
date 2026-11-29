from pathlib import Path
import json,itertools,collections,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
P=Path(__file__).resolve().parent;V=[v for v in range(1,128)if v.bit_count()<=3];E=list(itertools.combinations(range(7),2));B=json.loads((P/'upper-7-18-weight1.json').read_text());ini=[tuple(map(int,k))for k in B];allB=[tuple(collections.Counter(s)[i]for i in range(7))for s in itertools.combinations_with_replacement(range(7),5)];A=np.array([[sum(1-b[i]for i in range(7)if v>>i&1)==1 for b in allB] for v in V],np.int16);orig=[allB.index(b)for b in ini];cov=A[:,orig].sum(axis=1);need=np.maximum(0,10-cov);ww=np.array([(10,2,1)[v.bit_count()-1] for v in V]);print('residual',dict(collections.Counter(need)),need@ww,'/60',flush=True)
# LP integral or no result only; no numerical rejection used as mathematics.
from scipy.optimize import linprog
lp=linprog(np.ones(462),A_ub=-A,b_ub=-need,bounds=(0,None),method='highs');print('fractional unit addition',lp.fun,flush=True)
from scipy.sparse import csc_matrix
rr=milp(np.ones(462),integrality=np.ones(462),constraints=LinearConstraint(csc_matrix(A),need,np.full(63,np.inf)),bounds=Bounds(0,7),options={'time_limit':30,'mip_rel_gap':0})
if rr.x is not None:
 t=np.rint(rr.x).astype(int);cc=cov+A@t;assert (cc>=10).all();print('actual added',sum(t),'total',sum(t)+18,collections.Counter(cc),flush=True)
 if sum(t)<=7:
  w=collections.Counter(ini);w.update({allB[i]:int(n)for i,n in enumerate(t)if n});json.dump({''.join(map(str,k)):v for k,v in w.items()},open(P/'upper-10-25-weight1.json','w'))
else:print('no incumbent',rr.message,flush=True)
