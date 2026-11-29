"""Constructive only: search unit plane multicover 11 minus total two, in finite permutation invariance classes. A returned vector must pass native 64-point verification."""
import itertools,sys,collections,os
from pathlib import Path
import numpy as np
from scipy.optimize import Bounds,milp,LinearConstraint
P=Path(__file__).resolve().parent
B=list(b for b in itertools.product(range(6),repeat=7)if sum(b)==5);iB={b:i for i,b in enumerate(B)}
V=[s for s in range(128)if 1<=s.bit_count()<=3]
H=np.array([[sum(b[j]for j in range(7)if s>>j&1)==s.bit_count()-1 for b in B]for s in V]+[[1]*462],int)
S={'dual5':[(1,0,2,3,4,5,6),(0,1,3,4,5,6,2)],'cy5':[(0,1,3,4,5,6,2)],'dual4':[(1,0,2,3,4,5,6),(0,1,3,4,5,2,6)],'cy4':[(0,1,3,4,5,2,6)],'dual3':[(1,0,2,3,4,5,6),(0,1,3,4,2,5,6)],'33':[(1,2,0,4,5,3,6)],'4cross':[(1,0,3,4,5,2,6)],'dualx':[(1,0,3,2,5,4,6)],'single':[(1,0,2,3,4,5,6)],'id':[tuple(range(7))]}
targets=[(1,2),(1,1),(1,3),(4,3),(1,7),(8,7),(3,3),(3,5),(3,12),(3,7),(3,28),(3,13),(7,7),(7,11),(7,25),(7,56)]
for mode in (sys.argv[1:]or list(S)):
 g=S[mode];gr=[tuple(iB[tuple(b[t]for t in p)]for b in B)for p in g];ss=set(range(462));orbs=[]
 while ss:
  o={min(ss)};u=list(o)
  while u:
   a=u.pop()
   for h in gr:
    x=h[a]
    if x not in o:o.add(x);u.append(x)
  orbs.append(o);ss-=o
 D=np.vstack([H[:,list(s)].sum(1)for s in orbs]).T
 for a,b in targets:
  Y=[11-(s==a)-(s==b)for s in V]+[27];r=milp(np.zeros(D.shape[1]),integrality=np.ones(D.shape[1]),bounds=Bounds(0,27),constraints=LinearConstraint(D,Y,[np.inf]*63+[27]),options={'time_limit':2,'mip_rel_gap':0})
  if r.x is not None:
   xx=np.rint(r.x).astype(int);vv=D@xx
   if vv[-1]==27 and np.all(vv[:63]>=Y[:63]):
    raw=[B[t]for n,o in zip(xx,orbs)for t in o for _ in range(n)];from collections import Counter
    cc={v:sum(sum(x*(1-y)for x,y in zip(v,o))==1 for o in raw)for v in itertools.product((0,1),repeat=6)};assert sum(max(11-z,0)for v,z in cc.items()if any(v))<=2
    print('TRUE WITNESS',a,b,mode,Counter(cc.values()),*(''.join(map(str,v))for v in raw),flush=True);(P/'candidate-two.txt').write_text(' '.join(''.join(map(str,v))for v in raw));quit()
  print(mode,len(orbs),a,b,'exploratory solver status',r.status,flush=True)
