"""Exclude an entire transitive orbit only via checked integer regional prices;
all real noncut maximal supports enter the upper bound. No solver status used."""
import numpy as np,sys
from scipy.optimize import linprog
from pathlib import Path
f=open(sys.argv[1]);g,h,k,m=map(int,next(f).split());need=np.fromstring(next(f),dtype=int,sep=' ');L=list(map(int,next(f).split()));D=[list(map(int,l.split())) for l in f];assert len(D)==m;A=np.array([d[2:2+k]+[d[0]-60] for d in D]);d=np.r_[need,-51];dst=Path(sys.argv[2]);active=np.array(range(m));ys=[];k0=k+1
# remove dominated types from fractional maximum, but recheck every price against ALL original.
J=np.unique(A,axis=0);keep=np.ones(len(J),bool)
for i,p in enumerate(J):
 if np.any(np.all(J>=p,axis=1)&np.any(J>p,axis=1)):keep[i]=False
T=J[keep];print('raw noncut regional vectors',len(J),'Pareto maximal',len(T),flush=True)
M=np.column_stack([T,-np.ones(len(T))]);B=np.vstack([M,np.r_[np.ones(k0),0.]]);b=np.r_[np.zeros(len(T)),1.];maxint=2**63-1
for i in list(active):
 if not np.any(active==i):continue
 target=d-A[i];res=linprog(np.r_[-target,h-1],A_ub=B,b_ub=b,bounds=[(0,None)]*k0+[(None,None)],method='highs')
 if res.success and res.fun < -1e-8:
  y=np.maximum(0,np.rint(res.x[:-1]*10**6).astype(np.int64));assert max(abs(A).max(),abs(d).max())*h*len(y)*y.max()*2<maxint
  vs=A@y;ok=vs[active]+(h-1)*vs.max()>=d@y
  if not np.all(ok):active=active[ok];ys.append(y.tolist())
with dst.open('w') as o:
 print(g,h,k,len(active),file=o);print(*need,file=o);print(*L,file=o)
 for j in active:print(*D[j],file=o)
with open(str(dst)+'.yp','w') as o:
 for y in ys:print(*y,file=o)
print(m,'->',len(active),'transitive orbits after',len(ys),'verified nonnegative integer regional capacities',flush=True)
