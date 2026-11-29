"""Numerical discovery only. Optimize all twelve physical row amplitudes inside their complete allowed intervals jointly with nine NMF labels. No high approximation loss proves a lower bound. Exact verification is mandatory for any candidate real construction."""
from pathlib import Path
import json,numpy as np,sys,time
from threadpoolctl import threadpool_limits
threadpool_limits(1)
p=Path(__file__).resolve().parent;t=p/'nativeGraph';z=json.load((t/'forced233699955_1.json').open());s=np.array(z['S'],float);phi=(1+5**.5)/2;s=s[:,:,0]+phi*s[:,:,1];sel=s>1e-12;H=np.where(sel.sum(axis=1)==10)[0];I=[i for i in range(24)if i not in H];X=s[I];X1=X.max(axis=1);X=X/X1[:,None];V=np.zeros_like(X);cap=np.zeros(22)
for l,i in enumerate(I):
 x=[h for h in H if np.all(sel[i]|~sel[h])]
 if x:assert len(x)==1;h=x[0];V[l]=s[h]/X1[l];cap[l]=np.min(X[l,sel[h]]/V[l,sel[h]])
norm=(V**2).sum(axis=1);iz=np.where(norm>0)[0];assert len(iz)==12
batches,steps,rep,k,seed=map(int,sys.argv[1:]);rng=np.random.default_rng(seed);best=1e9
for bat in range(batches):
 n=rep;a=cap[None,:,None]*rng.random((n,22,1));U=rng.random((n,22,k));v=rng.random((n,k,30));Y=X-a*V;U/=U.max(axis=1)[:,None,:];ids=np.arange(k);bestbat=1e9;tm=time.monotonic()
 for st in range(steps):
  C=Y@v.transpose(0,2,1);G=v@v.transpose(0,2,1)
  for j in ids:U[:,:,j]=np.maximum(0,U[:,:,j]+(C[:,:,j]-np.einsum('bik,bk->bi',U,G[:,:,j]))/np.maximum(G[:,j,j,None],1e-12))
  C=U.transpose(0,2,1)@Y;G=U.transpose(0,2,1)@U
  for j in ids:v[:,j]=np.maximum(0,v[:,j]+(C[:,j]-np.einsum('bk,bkt->bt',G[:,j,:],v))/np.maximum(G[:,j,j,None],1e-12))
  if st%3==2:
   err=X-U@v;a[:,iz,0]=np.clip((err[:,iz,:]*V[None,iz,:]).sum(axis=2)/norm[None,iz],0,cap[None,iz]);Y=X[None]-a*V
  if st%100==99 or st+1==steps:
   err=np.sqrt(((Y-U@v)**2).sum((1,2)));s0=np.argsort(err);j=s0[0]
   if err[j]<best:
    best=err[j];np.savez_compressed(t/f'K5halsvar{k}_{seed}.npz',U=U[j],v=v[j],a=a[j,:,0],row=I,scale=X1,cap=cap,err=err[j],relative=err[j]/np.linalg.norm(Y[j]));print('discovery only width',k,'seed',seed,'batch',bat,'iter',st,'sqrt SSE',err[j], 'relative',err[j]/np.linalg.norm(Y[j]),'cap count within 1e-8',np.sum(np.abs(a[j,iz,0]-cap[iz])<1e-8),flush=True)
  if st%300==299:rng.shuffle(ids)
 print('batch',bat,'seconds',round(time.monotonic()-tm,2),'best local',float(min(err)),flush=True)
