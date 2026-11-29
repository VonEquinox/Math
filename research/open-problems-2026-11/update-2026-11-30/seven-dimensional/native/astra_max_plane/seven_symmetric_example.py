"""Small symmetric orbit witnesses; the separate verifier uses only native point-plane incidence."""
import sys,json,itertools,math
from pathlib import Path
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
def parts(k,m=999):
 if not k:yield ();return
 for j in range(1,min(k,m)+1):
  for z in parts(k-j,j):yield(j,)+z
def build():
  O=[]
  for b in parts(6):
   b=tuple(b)+(0,)*(8-len(b));vs=set(itertools.permutations(tuple(1-i for i in b)))
   h=[sum(sum(a[:t])==1 for a in vs)for t in range(1,5)]
   O.append((b,len(vs),h))
  return O
def go(k):
 o=build();D=[7,12,15,16];r=k%16 if k%16<=4 else 0
 y=np.array([((k+v-1)//v)*v for v in D[:3]]+[((k-r+15)//16)*16]);A=np.array([x[-1]for x in o]).T
 z=milp(np.array([1.]*len(o)),integrality=np.ones(len(o)),bounds=Bounds(0,np.inf),constraints=LinearConstraint(A,y,y))
 print(k,z.message,flush=True)
 if z.x is None:return
 x=np.rint(z.x).astype('int64');assert np.array_equal(A@x,y)
 R=Path(__file__).parent/'certificate_examples';m=sum(v*s for v,(_,s,h)in zip(x,o))+r
 out=dict(n=7,k=k,m=int(m),central_const=r,orbits=[dict(deficit=list(b),mult=int(v))for v,(b,s,h)in zip(x,o)if v])
 (R/('seven_sym_k%d.json'%k)).write_text(json.dumps(out,indent=1)+'\n');print(out)
if __name__=='__main__': 
 for k in map(int,sys.argv[1:]):go(k)
