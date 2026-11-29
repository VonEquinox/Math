"""Finite constructive search only: equivariant visible response made with nonsymmetric deleted-label positive packets."""
import itertools,json,sys,random,warnings
from pathlib import Path
from math import comb
from collections import Counter
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from one_excess_symmetry import norm
from star_cover_witness import solve_mod
warnings.filterwarnings('ignore',message='Unrecognized options')
root=Path(__file__).parent
def run(k,limit,mode=0):
 cs=[(1,2,3),(4,5,6)] if mode!=4 else [(1,2,3)]
 gs=[]
 for powers in itertools.product(*(range(len(c))for c in cs)):
  pp=list(range(8))
  for c,t in zip(cs,powers):
   for i,v in enumerate(c):pp[v]=c[(i+t)%len(c)]
  gs.append(pp)
 def pm(S,p):
  v=sum(1<<p[i]for i in range(8)if S>>i&1);return v if v<128 else v^255
 points=set(range(1,128));ps=[]
 while points:r=min(points);ps.append(r);points-={pm(r,g)for g in gs}
 ns=set(norm(7,None));orb=[]
 while ns:
  a=min(ns);O={tuple(a[v]for v in p)for p in gs};ns-=O;orb.append(dict.fromkeys(O,1))
 base=json.loads((root.parent/'astra_cube6'/'cover-20-49-cyclic.json').read_text())
 def packet(l):
  d={}
  for normal,m in base.items():
   a=tuple(1-int(x)for x in normal);a=a[:l]+(0,)+a[l:];d[a]=m
  return d
 labels=set(range(8));fm=[]
 while labels:
  l=min(labels);O={p[l]for p in gs};labels-=O;c=Counter()
  for i in O:c.update(packet(i))
  orb.append(dict(c));fm.append(l)
 Z=np.array([[sum(w*(sum(a[i]for i in range(7)if s>>i&1)==1)for a,w in O.items())for O in orb]for s in ps],dtype='int64');y=np.array([k+(s==15)for s in ps]);m=(363*k+1)//140
 for p in [2,3,5,7,11,13]:
  try:solve_mod(Z%p,y%p,p,p)
  except AssertionError:print('bad',p,k,mode,flush=True);return
 cost=[sum(O.values())for O in orb];integ=np.ones(len(orb));lb=np.zeros(len(orb));ub=np.array([m//c for c in cost])
 if mode==3:
  # reward large macro compression; arbitrary feasible result is enough.
  obj=-np.array([0]*(len(orb)-len(fm))+cost[-len(fm):],dtype='float')
 elif mode==2:obj=np.array([sum(w*sum(x<0 for x in a)for a,w in O.items())for O in orb],dtype='float')
 else:obj=np.zeros(len(orb))
 res=milp(obj,integrality=integ,bounds=Bounds(lb,ub),constraints=LinearConstraint(Z,y,y),options={'time_limit':limit,'threads':1,'mip_rel_gap':1,'random_seed':mode+91,'presolve':True});print(k,mode,len(orb),len(ps),'macro labels',fm,'status',res.status,res.x is not None,flush=True)
 if res.x is None:return
 x=np.rint(res.x).astype('int64');assert np.array_equal(Z@x,y) and min(x)>=0;C=Counter()
 for O,t in zip(orb,x):
  if t:C.update({a:int(w*t)for a,w in O.items()})
 assert sum(C.values())==m
 for s in range(1,128):assert sum(w*(sum(a[i]for i in range(7)if s>>i&1)==1)for a,w in C.items())==k+(s==15)
 z=dict(n=7,k=k,m=m,E=15,planes=[dict(normal=a[:7],mult=t)for a,t in sorted(C.items())]);(root/'certificate_examples'/('seven_singledefect_%d.json'%k)).write_text(json.dumps(z,separators=(',',':'))+'\n');print('native verified',k,m,len(C),'packets',x[-len(fm):],flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
