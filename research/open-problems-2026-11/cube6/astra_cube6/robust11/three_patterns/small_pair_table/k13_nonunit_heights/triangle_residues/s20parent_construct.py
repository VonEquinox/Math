"""Try genuine subdecks or a small number of external unit rows of asymmetric twentyfold puncture, not necessarily a uniform period. Only fresh 128-point positives are conclusive."""
from collections import Counter
from pathlib import Path
import numpy as np,sys,json,random,warnings
from itertools import combinations,combinations_with_replacement,permutations
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;I=tuple(range(7));q=(0,1);E=[(i,)for i in I]+list(combinations(I,2))+list(combinations(I,3));H0=[tuple(map(int,l.split()))for l in(p/'plant-p0delta5.native').read_text().splitlines()];H5=[tuple(map(int,l.split()[1:]))for l in(p.parent.parent/'height_spectrum/h5.txt').read_text().splitlines()[1:]];R=[tuple(1-a.count(i)for i in I)for a in combinations_with_replacement(I,5)];w=Counter(H0);A=np.array([[sum(r[i]for i in S)==1for r in R]for S in E]);tg=np.array([6 if S==q else 13 for S in E]);ci={r:i for i,r in enumerate(R)};qs=7;rg=random.Random(6116);external=[]
for t in range(130):
 if t==0:allowed=sorted(w);caps=np.array([w[r]for r in allowed]);mx=0
 else:
  g=tuple(rg.sample(list(q),2)+rg.sample(list(range(2,7)),5));h=list(Counter(tuple(r[i]for i in g)for r in H5))
  if t<8:pool=h
  elif t%3==0:pool=rg.sample(R,22)
  elif t%3==1:pool=h+rg.sample(R,22)
  else:pool=rg.sample(R,90)
  allowed=sorted(set(w)|set(pool));caps=np.array([w[r]+(4 if r in pool else 0)for r in allowed]);mx=rg.choice((3,5,8,13))
 X=np.array([ci[r]for r in allowed]);B=A[:,X];ex=np.array([int(r not in w)for r in allowed]);M=np.vstack((B,np.ones(len(X),int),ex));L=np.array(list(tg)+[32,0]);U=np.array([32]*63+[32,mx]);opt=milp(-B[qs].astype(float)+np.array([rg.random()*.001 for r in allowed]),integrality=np.ones(len(X)),bounds=Bounds(0,caps),constraints=LinearConstraint(M,L,U),options={'threads':1,'time_limit':2.5 if t==0 else .7})
 if opt.x is not None:
  v=np.rint(opt.x).astype(int);H=[r for r,n in zip(allowed,v)for _ in range(n)];f=lambda s:sum(sum(r[i]for i in I if s>>i&1)==1for r in H);assert len(H)==32 and all(f(s)==0 if s in(0,127)else f(s)>=6 if s in(3,124)else f(s)>=13 for s in range(128));(p/'construct-s20parent-true.rows').write_text('TRUE k13 h='+str(f(3))+'\n'+''.join(' '.join(map(str,r))+'\n'for r in H));print('TRUE new near-deck',len(H),f(3),flush=True);break
 if t%10==0:print('trial',t,'with',mx,'outside searched',opt.status,'positive-only',flush=True)

