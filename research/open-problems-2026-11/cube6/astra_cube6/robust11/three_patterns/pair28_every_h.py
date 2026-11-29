from itertools import combinations_with_replacement
from collections import Counter
from pathlib import Path
import numpy as np,scipy.optimize as so,time,json,sys
p=Path(__file__).resolve().parent;out=p/'actual28';out.mkdir(exist_ok=True);rows=[tuple(1-z.count(i)for i in range(7))for z in combinations_with_replacement(range(7),5)];ix={c:i for i,c in enumerate(rows)}
def gen(gs):
 G={tuple(range(7))};old=set()
 while G!=old:
  old=set(G);G.update(tuple(v[j]for j in w)for v in old for w in gs)
 return G
A=(1,0,2,3,4,5,6);c5=(0,1,3,4,5,6,2);D=(0,1,2,6,5,4,3);body=(0,1,3,2,5,4,6);single=(0,1,3,2,4,5,6);c3=(0,1,3,4,2,5,6);c4=(0,1,3,4,5,2,6);mix=lambda g:tuple(A[j]for j in g)
Gset=[[A,c5,D],[c5,D],[A,c5],[c5],[A,c4],[c4],[A,c3],[mix(c4)],[c3],[A,body],[mix(body)],[single],[A],[]]
N=np.array([[int(sum(c[i]for i in range(6)if s>>i&1)==1)for c in rows]for s in range(64)],np.int16);V=[s for s in range(64)if s not in(0,3)];hvals=list(map(int,sys.argv[1:]))or[5,1,4,3,2,6,7,8,9,10,11,12,13,14,15]
for gs in Gset:
 G=gen(gs);seen=set();orbs=[]
 for i,c in enumerate(rows):
  if i in seen:continue
  v=sorted({ix[tuple(c[j]for j in g)]for g in G});seen.update(v);orbs.append(v)
 H=np.array([N[:,v].sum(axis=1)for v in orbs]).T;sz=np.array(list(map(len,orbs)));Cov=np.unique(H[V],axis=0);mat=np.vstack([Cov,H[3],sz]);n=len(orbs)
 for h in hvals:
  path=out/f'cover28-h{h}.json'
  if path.exists():continue
  lb=np.array([11]*len(Cov)+[h,28]);ub=np.array([28]*len(Cov)+[h,28]);r=so.milp(np.zeros(n),integrality=np.ones(n),bounds=so.Bounds(0,28//sz),constraints=so.LinearConstraint(mat,lb,ub),options={'time_limit':4.,'presolve':True})
  if r.x is None:continue
  w=np.rint(r.x).astype(int);assert np.all(w>=0)and np.all(mat@w>=lb)and np.all(mat@w<=ub);R=[j for t,L in zip(w,orbs)for _ in range(t)for j in L];y=N[:,R].sum(axis=1);assert len(R)==28 and y[0]==0 and y[3]==h and min(y[V])>=11
  path.write_text(json.dumps(dict(actual_h=h,rows=[rows[j]for j in R],q=3,hits=y.tolist()),separators=(',',':')));print('NATIVE',h,'group',len(G),'histogram intact only',Counter(map(int,y[V])),flush=True)
