"""Try genuine 127-point realizations of integer coarse orbit profiles. A NO/timeout for one such spectrum never proves a 7D graph impossible. An actual YES is re-multiplied on the original binary grid, in integers."""
from pathlib import Path
import numpy as np,json,gzip,sys,os
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csc_matrix
from itertools import combinations
from seven19_bulk_orbit_prices import get
from functools import cache
def search(folder,orig,sec):
 folder,orig=map(Path,(folder,orig));ix=json.loads((folder/'ix').read_text());jj=folder/'deep.json';J=get(jj);Z=json.load(gzip.open(jj.with_suffix('.fiber.gz'),'rt'));V=Z['source'];P=Z['autos'];G=J['edges'];xs=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)],dtype=np.int16);cut=np.array([(xs[:,i]!=xs[:,j]).astype(int)for i,j in G]);dem=7-cut.sum(axis=0);layer=np.array([min(s.bit_count(),8-s.bit_count())-1 for s in range(1,128)])
 @cache
 def native(i,o):
  fam={tuple([r[0]]+[r[1+p0]for p0 in p])for r in V[str(i)][o]for p in P};R=np.array(sorted(fam),dtype=np.int16);M=(R[:,0:1]==R[:,1:]@xs.T).astype(np.int8);assert len(R)==len({r.tobytes()for r in M});return R,M
 count={'tried':0,'ruled-by-point':0,'feasible':0,'no-primal':0}
 for buf,k in enumerate(ix):
  z=json.loads((orig/'cases'/f'case{k:04d}.json').read_text());assert z['st']=='yes';e,p=J['profiles'][buf];L=[];I=[];a=0
  for i,m in p:
   n=len(J['options'][str(i)]);I.extend((i,j)for j in range(n))
  for j,q in z['wit']:
   i,o=I[j];r,M=native(i,o);L.append((r,M,q))
  count['tried']+=1
  req=np.r_[dem,-dem-np.array(e)[layer]];R=[a for a,m,q in L];T=[np.c_[m,-m]for a,m,q in L];Q=np.array([q for a,m,q in L]);hi=[np.full(len(m),q) for a,m,q in L];impossible=False
  for it in range(5):
   if any(h.sum()<q for h,q in zip(hi,Q)):impossible=True;break
   best=np.stack([u[h>0].max(axis=0) for u,h in zip(T,hi)]);room=Q@best-req
   if min(room)<0:impossible=True;break
   changed=False
   for j,h in enumerate(hi):
    dv=best[j]-T[j];H=np.minimum(h,np.min(np.where(dv>0,room//np.maximum(dv,1),100),axis=1))
    if not np.array_equal(h,H):hi[j]=H;changed=True
   if not changed:break
  if impossible or any(h.sum()<q for h,q in zip(hi,Q)):count['ruled-by-point']+=1;continue
  R0=np.concatenate([r[h>0]for r,h in zip(R,hi)]);X=np.concatenate([t[h>0,:127]for t,h in zip(T,hi)]);cap=np.concatenate([h[h>0]for h in hi]);gg=np.concatenate([np.full((h>0).sum(),j)for j,h in enumerate(hi)]);eq=(gg[None,:]==np.arange(len(hi))[:,None]).astype(int);con=LinearConstraint(csc_matrix(np.r_[X.T,eq]),np.r_[dem,Q],np.r_[dem+np.array(e)[layer],Q]);res=milp(np.zeros(len(X)),integrality=np.ones(len(X)),constraints=con,bounds=Bounds(0,cap),options={'time_limit':sec,'presolve':True,'mip_rel_gap':0})
  if res.x is not None:
   u=np.rint(res.x).astype(int)
   if u.sum()==19-len(G) and min(X.T@u-dem)>=0 and np.array_equal(eq@u,Q):
    raw=[(1,*[int(i in a)for i in range(8)])for a in G]+[tuple(map(int,r))for r,n in zip(R0,u) for _ in range(n)];v=np.array(raw,dtype=int);hits=(xs@v[:,1:].T==v[:,0]).sum(axis=1);assert len(v)==19 and min(hits)>=7
    ans=dict(graph=J['graph'],planes=raw,point_hits=hits.tolist(),orig=k);print('REAL NATIVE 19',ans,flush=True);(folder/'REAL19.json').write_text(json.dumps(ans));return
  count['no-primal']+=1
  if buf%20==0:print(buf,count,flush=True)
 print('tested slice',count,flush=True)
if __name__=='__main__':search(sys.argv[1],sys.argv[2],float(sys.argv[3]))
