import sys,itertools,json
from seven_round_search_many import build,qs,R,group
from scipy.optimize import milp,Bounds,LinearConstraint
import numpy as np
from pathlib import Path
def go(gn,j,k,tm):
 A,ors,ps,w=build(gn);h=len(ps);m=(363*k+j)//140;assert m*140==363*k+j
 # Let native excess e>=0 be optimized by the solver, instead of going through expensive modular orbits.
 # Allow only exact harmonic budget and no specified layer choice.
 P=np.block([[A[:-1,:],-np.eye(h,dtype='int64')],[A[-1:,:],np.zeros((1,h),dtype='int64')]]);y=np.array([k]*h+[m]);ll=np.zeros(P.shape[1]);uu=np.array([m//len(O) for O in ors]+[3*j//v for v in w]);c=np.array([sum(sum(v<0 for v in a)for a in O) for O in ors]+[0]*h)
 for L in [0,1,2]:
  print('test',gn,j,k,L,flush=True)
  bounds=uu.copy()
  if L==0:
   for i,O in enumerate(ors):
    if max(a.count(0) for a in O)<2: bounds[i]=0
  elif L==1:
   for i,O in enumerate(ors):
    if min(O[0])<-2: bounds[i]=0
  sol=milp(c,integrality=np.ones(len(c)),bounds=Bounds(ll,bounds),constraints=LinearConstraint(P,y,y),options={'time_limit':tm,'mip_rel_gap':1,'threads':1,'presolve':True,'random_seed':37+j})
  if sol.x is None:continue
  x=np.rint(sol.x).astype('int64');assert np.array_equal(P@x,y)and min(x)>=0;C={v:int(b)for b,O in zip(x,ors)if b for v in O};out=dict(n=7,k=k,m=m,j=j,group=gn,planes=[dict(normal=a[:7],mult=b)for a,b in sorted(C.items())]);(R/('seven_round_j%03d_k%04d.json'%(j,k))).write_text(json.dumps(out,separators=(',',':'))+'\n');print('OK',gn,j,k,flush=True);return
if __name__=='__main__':
 for v in sys.argv[2:]:
  j,k=map(int,v.split(':'));go(sys.argv[1],j,k,7)
