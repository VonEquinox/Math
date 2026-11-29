"""Optional LP/MILP search for a finite (never a nonexistence proof) strongly symmetric native witness."""
import itertools,numpy as np,sys,json,warnings
from scipy.optimize import milp,Bounds,LinearConstraint
from math import comb
from pathlib import Path
from one_excess_symmetry import norm
from fractions import Fraction as F
warnings.filterwarnings("ignore",message="Unrecognized options")
def search(n,k,t=90,gd=True,mode=0):
 N=1<<n;Fmask=2*N-1;s=4;E=(1<<s)-1;cycles=([[1,2,3],[4,5,6]] if n==7 else [[1,2,3],[4,5,6,7,8]]);G=[]
 for pp in itertools.product(*[range(len(g))for g in cycles]):
  p=list(range(n+1))
  for g,h in zip(cycles,pp):
   for i,j in enumerate(g):p[j]=g[(i+h)%len(g)]
  G.append(p)
 def pm(z,p):
  a=sum(1<<p[i]for i in range(n+1)if z>>i&1);return a if a<N else Fmask^a
 points=set(range(1,N));rr=[]
 while points:
  u=min(points);rr.append(u);points-={pm(u,g)for g in G}
 S=set(norm(n,0 if gd else None));orbs=[]
 while S:
  c=min(S);O={tuple(c[i]for i in p)for p in G};S-=O;orbs.append(sorted(O))
 Z=np.array([[sum(sum(c[i] for i in range(n)if m>>i&1)==1 for c in O)for O in orbs] for m in rr],dtype='int64')
 y=np.array([k+int(u==E)for u in rr],dtype='int64');H=sum(F(1,i)for i in range(1,n+1));m=int(k*H+F(1,4*comb(n,4)))
 obj=np.zeros(len(orbs)) if mode==0 else np.array([sum(1+sum(a<0 for a in c) for c in O)for O in orbs],dtype='float')
 r=milp(obj,integrality=np.ones(len(orbs)),bounds=Bounds(0,[m//len(O)for O in orbs]),constraints=LinearConstraint(Z,y,y),options={'time_limit':t,'threads':1,'mip_rel_gap':1,'presolve':True,'random_seed':mode+23})
 print(n,k,gd,mode,len(orbs),len(rr),r.status,r.x is not None,r.message,flush=True)
 if r.x is not None:
  x=np.rint(r.x).astype('int64');assert np.array_equal(Z@x,y)
  P=[{'normal':c[:n],'mult':int(v)} for O,v in zip(orbs,x) if v for c in O];assert sum(a['mult']for a in P)==m
  for z in range(1,N):
   assert sum(a['mult']for a in P if sum(c for i,c in enumerate(a['normal'])if z>>i&1)==1)==k+(z==E)
  path=Path(__file__).parent/'certificate_examples'/('tight_cyclic_%d_%d_g%d.json'%(n,k,gd));path.write_text(json.dumps(dict(n=n,k=k,m=m,cycles=cycles,E=E,protected=(0 if gd else None),planes=P),separators=(',',':'))+'\n');print(str(path),flush=True)
if __name__=='__main__':search(*map(int,sys.argv[1:]))
