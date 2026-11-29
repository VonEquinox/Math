"""Heuristic modular basic solutions, followed by exact verification (never any inference on a miss)."""
import numpy as np,glob,sys,random,time
from pathlib import Path
P=np.load(glob.glob('/tmp/maxplane_period18_(8, 8, 2)1.npz')[0]);G=P['G'];Y=P['Y'];L=P['L'];A=(G%3).astype(np.int32);B=(Y%3).astype(np.int32);u=np.max(np.maximum(G,0)/Y[:,None],axis=0);cost=L/1e6
def solv(o):
 W=A[:,o].copy();rhs=B.copy();h=0;piv=[]
 for j in range(W.shape[1]):
  ix=np.flatnonzero(W[h:,j])
  if not len(ix):continue
  i=h+ix[0];W[[i,h]]=W[[h,i]];rhs[[i,h]]=rhs[[h,i]]
  if W[h,j]==2:W[h]=(W[h]*2)%3;rhs[h]=rhs[h]*2%3
  f=W[:,j].copy();f[h]=0; active=np.flatnonzero(f)
  if len(active):W[active]=(W[active]-f[active,None]*W[h])%3;rhs[active]=(rhs[active]-f[active]*rhs[h])%3
  piv.append(j);h+=1
  if h==len(B):break
 assert not any(rhs[h:])
 x=np.zeros(A.shape[1],dtype=np.int32);x[o[piv]]=rhs[:h]
 return x, o[np.array(piv)], W[:h,np.argsort(o)]
def go(T):
 rng=np.random.default_rng(73);t0=time.time();best=1e20
 # Start from random modular Gaussian bases that cost little native capacity; each feasible integer residue continues to obey all congruences.
 while time.time()<t0+T:
  ord=np.argsort(np.log(.001+u+cost)*rng.uniform(.7,1.3,len(u))+rng.normal(scale=rng.uniform(.05,2),size=len(u)))
  x,piv,Q=solv(ord);s=Y-G@x;v=lambda s: sum(np.maximum(0,-s)/np.sqrt(Y))
  score=v(s);mp=np.isin(np.arange(len(x)),piv); pool=np.flatnonzero((~mp)&(u<rng.uniform(5,120)))
  for _ in range(30):
   best2=score;work=None
   for i in rng.permutation(pool):
    for d in [1,2]:
     z=(x[piv]-d*Q[:,i])%3-x[piv];r=s-G[:,piv]@z-G[:,i]*((x[i]+d)%3-x[i]);val=v(r)
     if val<best2:best2=val;work=(i,d,z,r)
   if work is None:break
   i,d,z,s=work;x[piv]+=z;x[i]=(x[i]+d)%3;score=best2
   if score<best:
    best=score;print('best',score,min(s),'cost',int(L@x),flush=True);np.save('/tmp/maxplane_native_solution.npy',x)
   if min(s)>=0:assert all((Y-G@x)%3==0);print('SUCCESS',flush=True);return
if __name__=='__main__':go(int(sys.argv[1]))
