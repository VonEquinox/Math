from pathlib import Path
from itertools import combinations,combinations_with_replacement,permutations
from collections import Counter
import numpy as np,sys,warnings,json
from scipy.optimize import milp,Bounds,LinearConstraint,linprog
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;I=tuple(range(7));q=(0,1);L=[(i,)for i in I]+list(combinations(I,2))+list(combinations(I,3));R={tuple(1-a.count(i)for i in I)for a in combinations_with_replacement(I,5)};best=50
for name,G in [('s2s5',[a+b for a in permutations(q)for b in permutations(I[2:])]),('s5',[q+b for b in permutations(I[2:])]),('c5',[q+tuple(2+(i+k)%5 for i in range(5))for k in range(5)]),('s2',[(0,1,2,3,4,5,6),(1,0,2,3,4,5,6)]),('all',[(0,1,2,3,4,5,6)])]:
 pool=R.copy();rows=[]
 while pool:
  u=min(pool);o={tuple(u[g[i]]for i in I)for g in G};pool-=o;rows.append(sorted(o))
 V=np.array([[sum(sum(r[i]for i in t)==1 for r in o)for o in rows]for t in L]);tt=np.array([5 if t==q else -1 if len(t)==3 and not set(t)&set(q)else 0 for t in L]);C=np.hstack((V,-V));w=np.array([len(o)for o in rows]*2);z=milp(w,integrality=np.ones(2*len(rows)),bounds=Bounds(0,49),constraints=LinearConstraint(C,tt,tt),options={'threads':1,'time_limit':18 if name!='all'else 55,'mip_rel_gap':0})
 print('symmetric signed trade',name,'candidate value',z.fun,'status',z.message,flush=True)
 if z.x is None:continue
 D=np.rint(z.x).astype(int);assert all(C@D==tt);a=D[:len(rows)];b=D[len(rows):];lhs=[r for o,n in zip(rows,a)for i in range(n)for r in o];rhs=[r for o,n in zip(rows,b)for i in range(n)for r in o];assert len(lhs)==len(rhs)
 if len(lhs)>=best:continue
 best=len(lhs);res={'m':best,'plus':lhs,'minus':rhs,'subgroup':name,'target':'5 at q, -1 at all ten triples avoiding q, 0 elsewhere'};(p/'five_unit_trade_real.json').write_text(json.dumps(res,separators=(',',':')));print('PASS true signed nonuniform move, each side',best,flush=True)

