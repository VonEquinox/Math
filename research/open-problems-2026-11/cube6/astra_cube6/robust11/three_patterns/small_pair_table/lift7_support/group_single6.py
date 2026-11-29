from pathlib import Path
from itertools import permutations,combinations_with_replacement
import numpy as np,sys,random,json,warnings
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;rows=sorted(tuple(1-z.count(i)for i in range(7))for z in combinations_with_replacement(range(7),5));idx={r:i for i,r in enumerate(rows)};B=(np.array([[(s>>i)&1 for i in range(6)]for s in range(64)])@np.array(rows)[:,:6].T==1).astype(int);I=tuple(range(7));G0=[(0,)+g for g in permutations(range(1,7))];examples=[];rng=random.Random(121);rng.shuffle(G0);keys=set()
def dot(g,h):return tuple(h[j]for j in g)
def mk(gs):
 g=[I];q={I}
 for a in g:
  for h in gs:
   b=dot(a,h)
   if b not in q:q.add(b);g.append(b)
 return g
def point(s,g):
 t=sum(1<<g[j]for j in range(6)if s>>j&1);return min(t,127^t)
for num in range(500):
 g=mk(rng.sample(G0,1+int(num%3==0)));key=tuple(sorted(g))
 if key in keys or not 2<=len(g)<=40:continue
 keys.add(key);S=set();O=[];vset=set();V=[]
 for j,c in enumerate(rows):
  if j in S:continue
  A={idx[tuple(c[i]for i in h)]for h in g};S.update(A)
  if len(A)<=15:O.append(sorted(A))
 for s in range(1,64):
  if s not in vset:V.append(s);vset.update(point(s,h)for h in g)
 W=np.array([B[:,q].sum(1)for q in O]).T;size=np.array([len(q)for q in O]);A=np.vstack((W[V],size));lo=[5 if s==1 else 6 for s in V]+[15];hi=[5 if s==1 else 15 for s in V]+[15];z=milp(np.zeros(len(O)),integrality=np.ones(len(O)),bounds=Bounds(0,15//size),constraints=LinearConstraint(A,lo,hi),options={'threads':1,'time_limit':.25,'mip_rel_gap':0})
 if z.x is not None:
  X=np.rint(z.x).astype(int);rr=[rows[j]for x,o in zip(X,O)for a in range(x)for j in o];y=[sum(sum(c[i]for i in range(6)if s>>i&1)==1 for c in rr)for s in range(64)];assert len(rr)==15 and y[0]==0 and y[1]==5 and min(y[2:])>=6;(p/'single65-group.json').write_text(json.dumps(dict(k=6,m=15,q=1,planes=[[1,c]for c in rr],hits=y),separators=(',',':')));print('YES order',len(g),flush=True);break
 if len(keys)%10==0:print('examined',len(keys),flush=True)
