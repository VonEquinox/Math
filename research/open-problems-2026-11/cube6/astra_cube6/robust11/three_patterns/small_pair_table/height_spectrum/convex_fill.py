"""Intervals of genuinely realized heights by bounded subdeck recombination of two known 32-sheet optima. A failed MILP says nothing globally."""
from pathlib import Path
from collections import Counter
from itertools import permutations
import numpy as np,json,random,warnings,sys
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;r=p.parents[1]
read=lambda fn:Counter(tuple(c)for d,c in json.loads((r/'positive_real_spectrum'/fn).read_text())['planes']if d==1)
B=read('strict-k13-m32.json');A=read('free-k13-m32.json');bs=np.array([[(s>>i)&1 for i in range(6)]for s in range(64)]);t=[i for i in range(1,64)if i!=3];rng=random.Random(9831);gg=[a+b for a in permutations(range(2))for b in permutations(range(2,7))];rng.shuffle(gg)
C=set()
for a,b in [(A,B),(A,A)]:
 for n,g in enumerate(gg):
  c=a+Counter({tuple(s[i]for i in g):u for s,u in b.items()});rows=list(c);W=(bs@np.array(rows)[:,:6].T==1).astype(int);U=np.array(list(c.values()))
  for h in (1,2,4,5,6):
   if (p/f'h{h}-bounded.txt').exists()or h>W[3]@U:continue
   Z=np.vstack((W[t],np.ones(len(rows)),W[3]));lo=[13]*62+[32,h];up=[32]*62+[32,h];z=milp([rng.random()*1e-9 for s in rows],integrality=np.ones(len(rows)),bounds=Bounds(0,U),constraints=LinearConstraint(Z,lo,up),options={'threads':1,'time_limit':.16,'mip_rel_gap':0})
   if z.x is None:continue
   x=np.rint(z.x).astype(int);yv=W@x;assert min(yv[t])>=13 and sum(x)==32 and yv[3]==h
   with (p/f'h{h}-bounded.txt').open('w')as f:
    print('TRUE 13 32 bounded exact height',h,file=f)
    for c,u in zip(rows,x):
     for j in range(u):print(1,*c,file=f)
   print('NATIVE',n,h,Counter(yv[t]),flush=True)
  if not(n%30):print(n,flush=True)
