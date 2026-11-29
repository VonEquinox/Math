"""Construct small one-star, one-designated-tight witnesses. Successful outputs always checked at all native points."""
import sys,json,random,itertools
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
from math import comb
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint

def run(n,k,s,inc,blocks,time=8):
 # designated good axis always index 0. Residue support target any s-set with prescribed inc.
 E={j for j in range(1,1+s-inc)}|({0}if inc else set());pts0=np.array(list(itertools.product(range(2),repeat=n))[1:],dtype=np.int32); em=tuple(int(i in E)for i in range(n));rhs=np.array([k+int(tuple(v)==em)for v in pts0],dtype=np.int32);Q=s*comb(n,s);H=sum(F(1,i) for i in range(1,n+1));size=k*H+F(1,Q);assert size.denominator==1
 cuts=[];i=0
 for b in blocks:cuts.append(range(i,i+b));i+=b
 assert i==n and cuts[0]==range(1);G=defaultdict(set)
 for A in range(1,1<<n):
  v=tuple((A>>j)&1 for j in range(n));R=[v]
  for i in range(1,n):
   if not v[i]:continue
   for t in range(2,sum(v)):
    a=list(v);a[i]=1-t;R.append(tuple(a))
  for z in R:G[sum((tuple(sorted(z[j]for j in c))for c in cuts),())].add(z)
 gs=[sorted(z) for z in G.values()];C=np.array([np.sum(pts0@np.array(v,dtype=np.int32).T==1,axis=1)for v in gs],dtype=np.int32).T
 rows=np.unique(C,axis=0,return_index=True)[1];A=C[rows];b=rhs[rows];names=[str(z)for z in blocks];r=milp(np.zeros(len(gs)),integrality=np.ones(len(gs)),constraints=LinearConstraint(A,b,b),bounds=Bounds(0,int(size)),options={'time_limit':time,'mip_rel_gap':0,'presolve':True,'threads':1});print(n,k,em,blocks,len(gs),len(A),r.status,r.x is not None,flush=True)
 if r.x is None:return False
 x=np.rint(r.x).astype('int64');assert min(x)>=0 and np.array_equal(C@x,rhs);planes=[{'normal':list(v),'mult':int(w)}for orb,w in zip(gs,x)if w for v in orb];assert sum(a['mult']for a in planes)==size.numerator and all(a['normal'][0]in (0,1)for a in planes);D=[sum(a['mult']for a in planes if a['normal'][j])for j in range(n)];assert D[0]==k and all(z>k for z in D[1:]);path=Path(__file__).parent/'certificate_examples'/('one_tight_n%d_k%d.json'%(n,k));path.write_text(json.dumps(dict(n=n,k=k,size=int(size),excess_point=em,group=blocks,axis_counts=D,planes=planes),separators=(',',':'))+'\n');print('CERT',path.name,'number of distinct traces',len(planes),'axes',D,flush=True);return True
if __name__=='__main__':
 n,k,s=map(int,sys.argv[1:4]);time=int(sys.argv[4]) if len(sys.argv)>4 else 10
 for inc in (1,0):
  a=s-inc;b=n-1-a
  for P in [[a,b],([a,1,b-1]if b>1 else []),([1,a-1,b]if a>1 else []),([a-1,1,b-1,1]if a>1 and b>1 else [])]:
   if P and run(n,k,s,inc,[1,*P],time):sys.exit(0)
