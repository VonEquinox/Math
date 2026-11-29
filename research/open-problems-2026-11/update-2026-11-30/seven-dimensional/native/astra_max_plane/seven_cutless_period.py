"""Compute genuine positive uniform covers at the sharp non-cut maximal fractional optimum."""
from seven_small_search import per, R
from seven_round_search_many import group
import numpy as np
from fractions import Fraction as F
from scipy.optimize import milp,Bounds,LinearConstraint
from collections import Counter
import json,sys,warnings
warnings.filterwarnings('ignore',message='Unrecognized options')
rep=[(1,(-2,-2,1,1,1,1,1,1)),(1,(-1,-1,-1,1,1,1,1,1)),(1,(-1,0,0,0,0,1,1,1)),(2,(0,0,0,0,1,1,1,1))]
def matrix(g):
 if g.startswith('Y'):
  from itertools import permutations, product
  off=0;blocks=[]
  for dig in g[1:]:
   n=int(dig);blocks.append(list(permutations(range(off,off+n))));off+=n
  assert off==8;G={sum(v,())for v in product(*blocks)}
 else:G=group(g)
 X=[];R0=[];U=set(range(1,128))
 while U:
  s=min(U);X.append(s);U-={min(y:=sum(1<<p[j]for j in range(8)if s>>j&1),255^y)for p in G}
 pts=np.array([[s>>j&1 for j in range(8)]for s in X],dtype=int);W=[]
 for d,a in rep:
  S=set(per(a))
  while S:
   v=min(S);O=sorted({tuple(v[j]for j in p)for p in G});S-=set(O);W.append((pts@np.array(O).T==d).sum(axis=1));R0.append((d,O))
 return np.array(W).T,R0
def run(g,q,t):
 A,O=matrix(g);k=8820*q
 bz=[float(q*v)for v in (F(1455,28),F(834,56),F(19220,280),F(2720,70))]
 b=np.array([int(bz[i])for d,Q in O for i,(dd,ss)in enumerate(rep)if dd==d and sorted(Q[0])==list(ss)]);assert len(b)==len(O)
 y=k-A@b;h=A.shape[1];res=milp(np.zeros(h),integrality=np.ones(h),bounds=Bounds(np.maximum(-30,-b),30),constraints=LinearConstraint(A,y,y),options=dict(time_limit=t,threads=1,mip_rel_gap=1.,presolve=True))
 if res.x is None:return print('none',g,q,res.status,A.shape,flush=True)
 u=np.rint(res.x).astype(int)+b;assert min(u)>=0 and np.all(A@u==k);C=[dict(den=d,normal=a[:7],mult=int(c))for (d,O1),c in zip(O,u)if c for a in O1]
 v=[sum(z['mult']for z in C if sum(w for j,w in enumerate(z['normal'])if s>>j&1)==z['den'])for s in range(128)];assert v==[0]+[k]*127 and sum(z['mult']for z in C)==24229*q
 (R/'certificate_examples'/('cutless7_first_q%02d_%s.json'%(q,g))).write_text(json.dumps(dict(k=k,m=24229*q,group=g,planes=C),separators=(',',':'))+'\n')
 print('YES',g,q,k,len(C),flush=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
