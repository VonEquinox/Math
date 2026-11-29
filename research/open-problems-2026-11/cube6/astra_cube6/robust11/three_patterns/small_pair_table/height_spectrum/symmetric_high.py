"""Constructive high-hole search. No negative is inferred from a numerical status. Each reported solution checked on all native 64 coordinates."""
from pathlib import Path
from itertools import permutations,combinations_with_replacement
from collections import Counter,defaultdict
import sys,json,numpy as np,warnings
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;G0=json.loads((p.parent/'marked-groups.json').read_text());db=Path(sys.argv[1]);H=int(sys.argv[2]);tm=float(sys.argv[3]);hmin=H;Hmax=9;q=3;R=35;nr=32;k=13
V0=list(range(64));V=[s for s in V0 if s and s!=q];levels=[min(s.bit_count(),7-s.bit_count())for s in V0];sing=[i for i in V0 if levels[i]==1];wt=[(0,10,2,1)[w]for w in levels];Gmat=np.array([[(s>>i)&1 for i in range(7)]for s in V0],int)
Us=[tuple(1-t.count(i)for i in range(7))for t in combinations_with_replacement(range(7),5)];U={a:i for i,a in enumerate(Us)};NC=[];base=set()
for l in db.read_text().splitlines():
 d,*x,e=map(int,l.split());c=tuple(sorted(x+[2*d-sum(x)]));base.add((d,c))
for d,c in sorted(base):
 w=sum(a for a,h in zip(wt,Gmat@c)if h==d);loss=60-w
 if 0<loss<=R-2*H:NC.extend([(d,t,loss)for t in set(permutations(c))])
C=[(1,c,0)for c in Us]+NC;B=(Gmat@np.array([c for d,c,l in C]).T==np.array([d for d,c,l in C])).astype(np.int16)
print('h,unit,one real',H,len(Us),len(NC),flush=True)
def image(s,g):
 w=sum(1<<g[i]for i in range(6)if s>>i&1);return min(w,127^w)
def go(gi):
 G=G0[gi];orbs=[];seen=set()
 for i,c in enumerate(Us):
  if i in seen:continue
  o={U[tuple(c[t]for t in g)]for g in G};seen.update(o)
  if len(o)<=32:orbs.append(tuple(sorted(o)))
 orbitL={tuple(sorted({g[j]for g in G}))for j in range(7)}
 for i,(d,c,l)in enumerate(NC):
  if all(len({c[j]for j in o})==1 for o in orbitL):orbs.append((len(Us)+i,))
 L=np.array([len(o)for o in orbs]);loss=np.array([sum(C[i][2]for i in o)for o in orbs]);A=np.array([B[:,o].sum(1)for o in orbs]).T;seen=set();reps=[]
 for s in V:
  if s not in seen:reps.append(s);seen.update(image(s,g)for g in G)
 T=np.vstack([A[reps],L,A[3],A[sing].sum(0),10*A[sing].sum(0)+loss+2*A[3],(loss>0).astype(int),loss]);lo=[13]*len(reps)+[32,H,91,910,0,0];up=[32]*len(reps)+[32,9,91+(R-2*H)//10,945,1,R-2*H]
 lb=np.array(lo);ub=np.array(up);sz=len(orbs);mode=sys.argv[5]if len(sys.argv)>=6 else 'both'
 for flag in ([None,0]if mode=='both'else [0]if mode=='pure'else[None]):
  bot=lb.copy();top=ub.copy()
  if flag==0:top[-2]=0;top[-1]=0
  f=milp(-A[3]*.01+np.random.default_rng(gi+H).random(sz)*.0001,integrality=np.ones(sz),bounds=Bounds(0,32//L),constraints=LinearConstraint(T,bot,top),options={'threads':1,'time_limit':tm,'mip_heuristic_effort':.6})
  if f.x is not None:
   z=np.rint(f.x).astype(int);R0=[C[j][:2]for o,v in zip(orbs,z)for _ in range(v)for j in o];y=[sum(sum(c[j]for j in range(6)if u>>j&1)==d for d,c in R0)for u in range(64)];assert len(R0)==32 and not y[0] and min(y[j]for j in V)>=13 and y[3]>=H
   dest=p/f'group-high-{H}-actual-{y[3]}-G{gi}.json';dest.write_text(json.dumps(dict(k=13,m=32,actual_h=y[3],planes=R0,hits=y,group=gi),separators=(',',':')));print('GENUINE',dest,Counter(y[j]for j in V),flush=True);return True
  print('group',gi,len(G),'vars',sz,'pure' if flag==0 else 'mixed','suggested status',f.status,flush=True)
  if f.status==2:break
 return False
for gi in(map(int,sys.argv[4].split(','))if len(sys.argv)>4 else range(56)):
 if go(gi):break
