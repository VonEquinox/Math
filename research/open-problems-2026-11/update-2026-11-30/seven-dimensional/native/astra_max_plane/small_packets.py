from pathlib import Path
from math import comb
from fractions import Fraction as F
import json
import numpy as np
from scipy.optimize import Bounds,LinearConstraint,milp
from one_excess_symmetry import norm
def go(n,k,e,s,h=1):
 C=norm(n,None);N=1<<n;X=np.array([[j>>i&1 for i in range(n)]for j in range(1,N)]);A=(X@np.array(C).T[:n,:]==1).astype('int64');E=(1<<s)-1;y=np.array([k+e*(j==E)for j in range(1,N)]);H=sum(F(1,i)for i in range(1,n+1));m=k*H+F(e,s*comb(n,s))
 if m.denominator!=1:return
 r=milp(np.zeros(len(C)),integrality=np.ones(len(C)),bounds=Bounds(0,int(m)),constraints=LinearConstraint(A,y,y),options={'time_limit':h,'mip_rel_gap':1})
 print(n,k,s,e,r.status,r.x is not None,flush=True)
 if r.x is None:return
 z=np.rint(r.x).astype('int64');assert np.array_equal(A@z,y)and int(sum(z))==m
 T=dict(n=n,k=k,m=int(m),E=E,e=e,planes=[dict(normal=a,mult=int(x))for a,x in zip(C,z)if x]);out=Path(__file__).parent/'certificate_examples'/('packet%d_%d_%d_%d.json'%(n,k,s,e));out.write_text(json.dumps(T,separators=(',',':'))+'\n')
if __name__=='__main__':
 for n,s in [(3,2),(4,2),(4,1),(5,2),(5,3),(6,3),(6,2)]:
  seen=set()
  for k in range(1,66):
   for e in range(1,4):
    if e in seen:continue
    w=k*sum(F(1,i)for i in range(1,n+1))+F(e,s*comb(n,s))
    if w.denominator==1:
     go(n,k,e,s,3 if n<=5 else 4)
     if list((Path(__file__).parent/'certificate_examples').glob('packet%d_%d_%d_%d.json'%(n,k,s,e))):seen.add(e)
