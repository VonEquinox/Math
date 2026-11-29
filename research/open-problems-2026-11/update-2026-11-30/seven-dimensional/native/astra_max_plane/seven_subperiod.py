from pathlib import Path
from itertools import combinations
from fractions import Fraction as F
import json,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from star_cover_witness import solve_mod
import sys,warnings
warnings.filterwarnings("ignore",message="Unrecognized options")
def go(q,t=90):
 root=Path(__file__).parent/'certificate_examples';J=json.loads((root/'tight_cyclic_7_393_g0.json').read_text());cs=[z['normal']for z in J['planes']];lim=np.array([z['mult']for z in J['planes']]);X=np.array([[s>>i&1 for i in range(7)]for s in range(1,128)]);A=(X@np.array(cs).T==1).astype('int64');y=np.array([q]*127);g=None
 for p in [2,3,5,7,11,13,17,19,23]:
  try:x=solve_mod(A%p,y%p,p,p)
  except AssertionError:print('EXCLUDED fixed support mod',p,flush=True);return
 print('PASSED rational small-prime necessities',q,len(cs),flush=True)
 r=milp(np.zeros(len(cs)),integrality=np.ones(len(cs)),bounds=Bounds(0,lim),constraints=LinearConstraint(A,y,y),options={'time_limit':t,'threads':1,'mip_rel_gap':1})
 print(q,r.status,r.x is not None,flush=True)
 if r.x is None:return
 x=np.rint(r.x).astype('int64');assert np.array_equal(A@x,y)and np.all(x<=lim)and min(x)>=0
 w=lim-x;k=393-q;E=15;out=[dict(normal=c,mult=int(a))for c,a in zip(cs,w)if a]
 yy=A@w;assert all(c==k+int(s==E)for s,c in enumerate(yy,1))
 (root/('seven_singledefect_%d.json'%k)).write_text(json.dumps(dict(k=k,m=int(sum(w)),planes=out),separators=(',',':'))+'\n')
if __name__=='__main__':go(*map(int,sys.argv[1:]))
