"""Primal. Glue a verified 26-sheet 5-cube system onto one side of a cross-edge, and solve only one-variable layer choices for the other side. A printed witness is checked natively; NO is only about designated template/solver, never decisive for all candidates."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
import json,sys
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
p=Path(__file__).resolve().parent
if len(sys.argv)>2:bs=json.loads(Path(sys.argv[2]).read_text())
else:bs=[json.loads((p.parents[1]/'small/five-small-witnesses.json').read_text())['11']]
secs=float(sys.argv[1]); seen=set()
for ix,bb in enumerate(bs):
 for h in range(6):
  Y=[];tmp=[]
  for d,a,w in bb:
   c=a+[2*d-sum(a)];z=c[:h]+c[h+1:]
   Y.append([sum(z[j]for j in range(5)if s>>j&1)for s in range(32)]);tmp.append((d,z,w))
  assert sum(z[2]for z in tmp)==26
  assert all(sum(m for y,(d,a,m) in zip(Y,tmp)if y[s]==d)>=11 for s in range(1,32))
  for i in range(5):
   q=1<<i; nn=[]; cols=[];meta=[];mx=[]
   for j,((d,a,m),y) in enumerate(zip(tmp,Y)):
    vs=sorted(set(y));n=len(vs);nn.append(n)
    for v in vs:
     cols.append([int(t==v)for t in y]+[int(k==j)for k in range(len(Y))]);meta.append((d,a+[d-v],j));mx.append(m)
   A=np.array(cols,dtype=int).T;L=np.array([0 if s==q else 10 for s in range(32)]+[t[2]for t in tmp]);U=np.array([5 if s==q else 26 for s in range(32)]+[t[2]for t in tmp])
   # Distinct identical copies can pick different integer levels. Solvers provide candidates only.
   r=milp(-A[q].astype(float),integrality=np.ones(len(meta)),constraints=LinearConstraint(csc_matrix(A),L,U),bounds=Bounds(0,mx),options={'time_limit':secs})
   print(ix,h,i,n if not meta else len(meta),'status',r.status,'has',r.x is not None,flush=True)
   if r.x is not None:
    x=np.rint(r.x).astype(int);assert np.all(A@x>=L)and np.all(A@x<=U)
    rows=[(1,[0,0,0,0,0,1])]+[(d,a)for (d,a,j),m in zip(meta,x)for _ in range(m)]
    H=[sum(sum(z for j,z in enumerate(a)if s>>j&1)==d for d,a in rows)for s in range(64)];assert len(rows)==27 and H[0]==0 and min(H[s]for s in range(1,64)if s!=q+32)>=11
    print('TRUE native',q+32,H[q+32],Counter(H),flush=True);(p/'pair-hole-27-witness.json').write_text(json.dumps(dict(hole=q+32,rows=rows,hits=H)));quit()
