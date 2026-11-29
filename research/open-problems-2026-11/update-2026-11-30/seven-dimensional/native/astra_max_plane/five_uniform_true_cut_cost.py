"""Exact five-dimensional fractional and integer equality witnesses for cost=3m+c. Search is optional and an unsuccessful search is not an obstruction."""
import numpy as np
from pathlib import Path
from itertools import permutations
import json,sys
from math import comb
P=Path(__file__).parent;N=6;X=np.array([[s>>i&1 for i in range(6)]for s in range(1,32)],dtype=np.int16);Z=[(1,(-1,0,0,1,1,1)),(2,(0,0,1,1,1,1)),(3,(1,1,1,1,1,1))];cost=lambda a,d:4 if set(a)=={0,d}and sum(v==d for v in a)==2 else 3
def verify(H,k):
 r=np.array([sum(v*(sum(a) == 2*d and int(x@a)==d) for v,d,a in H) for x in X]);c=sum(v*cost(a,d)for v,d,a in H);assert set(r)=={k}and 5*c==39*k;return c
def try10(k,secs):
 from five7_cut_frontier import gen
 from scipy.optimize import milp,Bounds,LinearConstraint
 A,C,H=gen();lev=np.array([min(s.bit_count(),6-s.bit_count())for s in range(1,32)]);y=np.array([[3,2,3][i-1]for i in lev]);cost=C+3;live=np.flatnonzero(A@y==10*cost);B=A[live].T;assert min(B.sum(axis=0))==10
 # orbits under cyclic subgroups and no restriction; any feasible witness verified on the actual 31 points; unfound does not imply NO.
 ix={tuple(H[i]):j for j,i in enumerate(live)};perms=[[0,1,2,3,4,5],[1,2,0,4,5,3],[1,2,3,4,0,5],[1,2,3,4,5,0],[1,0,3,2,5,4],[1,2,0,3,4,5]]
 for p in perms[1:]+perms[:1]:
  rem=set(range(len(live)));O=[]
  while rem:
   j=min(rem);Q=[];d,*a=H[live[j]]
   while j not in Q:
    Q.append(j);a=[a[z]for z in p];j=ix[(d,*a)]
   rem-=set(Q);O.append(Q)
  M=np.stack([B[:,o].sum(axis=1)for o in O],axis=1)
  z=milp(np.ones(len(O)),integrality=np.ones(len(O)),bounds=Bounds(0,k),constraints=LinearConstraint(M,k,k),options={'threads':1,'time_limit':secs})
  if z.x is None:continue
  w=np.rint(z.x).astype(int);assert np.all(M@w==k);ans=[(int(v),int(H[live[j]][0]),list(map(int,H[live[j]][1:])))for v,o in zip(w,O) if v for j in o];c=verify(ans,k);print('YES',k,c,len(ans),p,flush=True);(P/'certificate_examples'/f'five_cost_uniform_{k}.json').write_text(json.dumps(ans,separators=(',',':'))+'\n');return True
 return False
if __name__=='__main__':
 H=[(1,d,a)for d,u in Z[:2]for a in set(permutations(u))]+[(3,*Z[2])];print('explicit 30-cover',verify(H,30),sum(v for v,d,a in H),flush=True)
 S=[(3,1,(-1,-1,1,1,1,1)),(10,1,(-1,0,0,1,1,1)),(26,1,(0,0,0,0,1,1)),(2,2,(0,0,1,1,1,1)),(1,3,(1,1,1,1,1,1))];big=[(q,d,a)for q,d,z0 in S for a in set(permutations(z0))];assert len(big)==106;print('full-active 460-cover',verify(big,460),'sheets',sum(q for q,d,a in big))
 for fname in sorted((P/'certificate_examples').glob('five_cost_uniform_*.json')):
  k=int(fname.stem.split('_')[-1]);print('verified',k,verify(json.loads(fname.read_text()),k),flush=True)
 if len(sys.argv)>1:try10(int(sys.argv[1]),float(sys.argv[2]))
