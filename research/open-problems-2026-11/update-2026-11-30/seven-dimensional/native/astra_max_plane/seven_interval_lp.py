"""Exact integer-interval pruning of priced native cube covers. LP is a dual-proposal oracle only: each admitted bound is recomputed with integer column knapsack. No solver infeasibility/timeout is accepted."""
import numpy as np,sys,time,json,warnings,os
from pathlib import Path
from scipy.optimize import linprog
warnings.filterwarnings('ignore');P=Path(__file__).parent
class Engine:
 def __init__(self,f,lim,sec,seed):
  with open(f)as F:
   self.t,self.r,n=map(int,F.readline().split());self.lo=np.fromstring(F.readline(),dtype=int,sep=' ');self.hi=np.fromstring(F.readline(),dtype=int,sep=' ');ls=[l.split()for l in F]
  self.X=np.array([[int(v) for v in l[2]]for l in ls]).T;self.U=np.array([int(l[0])for l in ls]);self.ids=np.array([int(l[1])for l in ls]);self.rng=np.random.default_rng(seed);self.ns=0;self.c0=0;self.elim=0;self.t0=time.perf_counter();self.lim=lim;self.sec=sec;self.best=0;self.list=[];self.fn=Path(f);self.unknown=0
 def solve(self):
  j=np.arange(len(self.U));return self.dfs(j,self.U,self.lo,self.hi,self.t,[],True,0)
 def dfs(self,J,U,L,H,t,sol,strong,depth):
  self.ns+=1;n=len(J);X=self.X[:,J];
  if self.ns>self.lim or time.perf_counter()-self.t0>self.sec:self.unknown+=1;return None
  if t<0 or U.sum()<t or np.any(H<0)or np.any(L>t):return False
  if not t:return sol if np.all(L<=0)else False
  # Original lower may be negative after a forced positive; upper capped at available count, columns clipped by individual rows.
  L=np.maximum(0,L);H=np.minimum(t,H);U=np.minimum(U,t);U=np.minimum(U,np.where(X!=0,H[:,None],t-L[:,None]).min(axis=0));
  if np.any(U<=0):return self.dfs(J[U>0],U[U>0],L,H,t,sol,strong,depth)
  if np.any(X@U<L)or np.any(U.sum()-X@U<t-H):return False
  if n==1:
   return sol+[int(J[0])]*t if t<=U[0]and np.all(t*X[:,0]>=L)and np.all(t*X[:,0]<=H)else False
  up=np.flatnonzero(H<t);dn=np.flatnonzero(L>0);B=np.vstack([X[up],-X[dn]]);b=np.r_[H[up],-L[dn]];Bf=np.ascontiguousarray(B,dtype=float);z=np.zeros(n,dtype=int);opts=dict(threads=1,presolve=True);bounds=np.c_[z,U];total=np.ones((1,n));osc=False
  side=lambda val:np.where(val>0,1,0)
  def valid(c,h,sign=1):
   for scale in (10000,1000000,100000000):
    y=np.maximum(0,np.rint(h*scale)).astype(np.int64);r=scale*c-y@B;order=np.argsort(-r);uu=U[order];s=np.cumsum(uu);k=np.searchsorted(s,t);v=(r[order[:k]]@uu[:k] if k else 0)+r[order[k]]*(t-(s[k-1]if k else 0));bound=int((y@b+v)//scale)
    if bound<sign:return bound
   return None
  Z=linprog(np.r_[np.zeros(n),1.],A_ub=np.c_[Bf,-np.ones(len(B))],b_ub=b,A_eq=np.c_[total,0.],b_eq=[t],bounds=np.vstack([bounds,[0,np.inf]]),options=opts)
  if not Z.success:return None
  if Z.fun>1e-7:
   if valid(z,-Z.ineqlin.marginals,0)is not None:self.c0+=1;return False
  base=Z.x[:n];rng=self.rng
  def objective(c):return linprog(-c,A_ub=Bf,b_ub=b,A_eq=total,b_eq=[t],bounds=bounds,options=opts)
  # Prioritize variables whose best possible value falls below the next integer; exact certificate must witness that before deletion.
  if strong:
   perm=list(np.flatnonzero(base<.999));rng.shuffle(perm);work=perm if depth==0 else perm[:min(24,len(perm))];changed=0;U1=U.copy()
   for i in work:
    c=z.copy();c[i]=1;r=objective(c)
    if not r.success:continue
    a=int(np.floor(-r.fun+1e-6))
    if a<U[i]:
     ub=valid(c,-r.ineqlin.marginals,a+1)
     if ub is not None:U1[i]=min(U1[i],ub);changed+=1;self.elim+=int(ub==0)
    if time.perf_counter()-self.t0>self.sec:break
   if changed:
    if depth==0:print('root refine',n,changed,int(sum(U1>0)),self.fn.name,flush=True)
    if np.any(U1<0):return False
    return self.dfs(J[U1>0],U1[U1>0],L,H,t,sol,depth==0 or changed>=3,depth)
  # Find an alternative feasible point chosen for a fractional branch; rounded success always checked against every row.
  if Z.fun>1e-6:
   return None
  x=base;q=np.rint(x).astype(int)
  if q.sum()==t and min(q)>=0 and np.all(q<=U)and np.all(X@q>=L)and np.all(X@q<=H):return sol+[int(i)for i,v in zip(J,q)for _ in range(v)]
  if np.max(np.abs(x-q))<1e-7:return None
  fr=x%1;score=np.minimum(fr,1-fr)+.001*rng.random(n);i=int(np.argmax(score));bound=int(np.floor(x[i]));get=np.arange(n)!=i;unknown=False
  # Integer split into case x_i >= floor(x*)+1 and x_i <= floor(x*), exhaustive; update residual exactly.
  branches=(1,0)if x[i]-bound>=.5 else(0,1)
  for k in branches:
   if k:
    l=bound+1;uu=U.copy();uu[i]-=l;I=uu>0;res=self.dfs(J[I],uu[I],L-l*X[:,i],H-l*X[:,i],t-l,sol+[int(J[i])]*l,depth<1,depth+1)
   else:
    uu=U.copy();uu[i]=bound;I=uu>0;res=self.dfs(J[I],uu[I],L,H,t,sol,depth<1,depth+1)
   if isinstance(res,list):return res
   if res is None:unknown=True
  return None if unknown else False
if __name__=='__main__':
 for f in sys.argv[4:]:
  E=Engine(f,int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]));ans=E.solve();print('result',f,'YES'if isinstance(ans,list)else('verified NO'if ans is False else 'OPEN'),E.ns,E.c0,E.elim,'wall',round(time.perf_counter()-E.t0,2),[int(E.ids[v])for v in ans]if isinstance(ans,list)else '',flush=True)
