from pathlib import Path
from itertools import combinations_with_replacement,permutations
from collections import Counter
import numpy as np,scipy.optimize as so,json,sys
p=Path(__file__).resolve().parent;o=p/'actual28';aa=list(permutations(range(7))) # only normalised integer coefficient rows; orbit families expanded after filtering
G=[(0,1,2+i%5,2+(i+1)%5,2+(i+2)%5,2+(i+3)%5,2+(i+4)%5)for i in range(5)]
def key(c):return min(tuple(c[i] for i in g)for g in G)
def expand(c):return set(tuple(c[i]for i in g)for g in G)
def covered(c,D):return tuple(int(sum(c[j]for j in range(6)if s>>j&1)==D)for s in range(64))
cs=[tuple(1-z.count(i)for i in range(7))for z in combinations_with_replacement(range(7),5)];summ=lambda C,D:np.array([covered(c,D)for c in C],np.int64).sum(axis=0)
vir=[s for s in range(1,64)if s!=3];targ=1
for addreal in [False,True]:
 items={(1,key(c))for c in cs if sum(c[:2])!=1}
 if addreal:
  for f in (p/'../../../astra_clifton4/real_orbits6.tsv').resolve().open():
   D,*c,mask=map(int,f.split());c.append(2*D-sum(c))
   for z in set(permutations(c)):
    if sum(z[:2])==D:continue
    if sum(v==D for v in z)<3:continue
    items.add((D,key(z)))
 orbs=sorted(items);H=np.array([summ(expand(c),D)for D,c in orbs]);size=np.array([len(expand(c)) for D,c in orbs]);assert not H[:,3].any()
 for t in range(3):
  f=(t,5-t,1,1,1,1,1);target=np.array(covered(f,5));assert target[3]==1
  ids=np.unique(np.array([tuple(H[:,s])+tuple([target[s]])for s in vir]),axis=0);mat=np.vstack([ids[:,:-1],size]);lb=np.array((11-ids[:,-1]).tolist()+[27]);ub=[28]*(len(lb)-1)+[27];m=so.milp(np.zeros(len(size)),bounds=so.Bounds(0,27//size),integrality=np.ones(len(size)),constraints=so.LinearConstraint(mat,lb,ub),options={'time_limit':12})
  print('tested',addreal,t,len(size),m.message,flush=True)
  if m.x is None:continue
  w=np.rint(m.x).astype(int);R=[(5,f)]+[(D,z)for (D,c),n in zip(orbs,w)for i in range(n)for z in expand(c)];y=np.array([covered(c,D)for D,c in R]).sum(axis=0);assert len(R)==28 and y[0]==0 and y[3]==1 and min(y[vir])==11
  (o/'rational-h1.json').write_text(json.dumps(dict(h=1,native_rows=R,actual_hits=y.tolist()),separators=(',',':')));print('TRUE',Counter(y[vir]),flush=True);exit()
