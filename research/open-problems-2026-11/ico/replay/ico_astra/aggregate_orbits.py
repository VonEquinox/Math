"""Group-invariant certificates for arbitrary (not assumed equivariant) rectangle families.
Enumerate ALL maximal support rectangles modulo information-preserving coordinate symmetries.
"""
from positive_orbits import *
from reflection_search import action,Gtab
from functools import reduce
from numpy import array
from scipy.optimize import linprog
import numpy as np,itertools

def reps():
 n,m=32,30;S=load(False);sm=[sum(1<<j for j,x in enumerate(r) if x!=O) for r in S];pool={(1<<30)-1}
 for q in sm:pool|={x&q for x in pool}
 # a maximal rectangle is determined by its column set, so only column masks are needed to mark orbits.
 pool.discard(0);pool.discard((1<<30)-1);ar=[]
 while pool:
  c=pool.pop();c=min(action(Q,c) for R,Q in Gtab);oc={action(Q,c) for R,Q in Gtab};pool-=oc;b=sum(1<<i for i,d in enumerate(sm) if c&d==c);assert b; ar.append((b,c,len(oc)))
 ar.sort();q=sum(w for b,c,w in ar);assert q==1509714;print('reps',len(ar),'rectangles',q,flush=True);return ar
RFILE=here/'rectangle_orbit_counts.npz'
def canon():
 rr=reps();ms=[[sum(1<<j for a,j in A if a==i) for i in range(32)] for _,_,A in orbs];rows=[]
 for b,c,sz in rr:
  ids=[i for i in range(32) if b>>i&1];rows.append([sum((mt[i]&c).bit_count() for i in ids) for mt in ms]);
 np.savez_compressed(RFILE,counts=np.asarray(rows,dtype=np.int16),reps=np.asarray(rr,dtype=np.int64),sizes=np.array([len(A) for f,v,A in orbs]));return np.asarray(rows)

def dual(c,rhs):
 res=linprog(-rhs,A_ub=c,b_ub=np.ones(len(c)),bounds=(0,None),method='highs');assert res.success;y=res.x;w=np.round(y*10**7).astype(np.int64);obj=rhs@w;bound=np.max(c@w);return int(obj),int(bound),list(map(int,w))

def scout():
 if not RFILE.exists():canon()
 data=np.load(RFILE);c=data['counts'].astype('int64');d=data['sizes'];cc=np.unique(c,axis=0);print('distinct count patterns',len(cc),'sizes',list(d),flush=True)
 for q in range(-1,10):
  # If all possible private cells confined to orbits 0..q then demand=2 on all other cells.
  # Compute a rigorous lower for any such cover, whether or not its geometry is symmetric.
  rhs=d*(1+(np.arange(10)>q));obj,z,w=dual(cc,rhs);print('largest private <=',q,'lower exact',obj,z,'=',obj/z,'w',w,flush=True)
 for q in range(10):
  for other in (-1,):
   rhs=d*(1+(np.arange(10)==q));obj,z,w=dual(cc,rhs);print('orbit',q,'if no priv lower=',obj/z,'exact',obj,z,'w',w,flush=True)
if __name__=='__main__':scout()
