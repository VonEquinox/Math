"""Small-memory, integer-verified group pricing. Keep rows for only the maximising slot choices instead of ever constructing the huge full LP. Floating simplex is a proposal; every NO verified by a strict integer bound."""
from seven19_bulk_orbit_prices import get
from scipy.optimize import linprog
from pathlib import Path
import numpy as np,sys,json,time,os
def cmpcase(J,k,itmax=85,seconds=2):
 e,pr=J['profiles'][k];p=len(J['layers']);D0=np.asarray(J['target']);d=np.r_[D0,-D0[:p]-np.asarray(e)[J['layers']]];q=np.array([c for i,c in pr]);O=[J['options'][str(i)]for i,n in pr]
 if not all(map(len,O)):return ['empty']
 V=[np.c_[w,-w[:,:p]]for w in O];U=[np.full(len(w),c,dtype='int8')for w,c in zip(V,q)];m=len(d);g=len(q)
 for t in range(3):
  if any(not np.any(u)for u in U):return ['coord']
  mx=np.stack([w[u>0].max(axis=0)for w,u in zip(V,U)]).astype('int64');gap=q@mx-d
  if gap.min()<0:return ['coord']
  change=False
  for j,(w,u)in enumerate(zip(V,U)):
   for z in range(len(d)):
    loss=mx[j,z]-w[:,z];b=gap[z];ix=(loss>0)&(loss*u>b)
    if np.any(ix):u[ix]=b//loss[ix];change=True
  if not change:break
 if any(sum(map(int,u))<k for u,k in zip(U,q)):return ['coord']
 V=[v[u>0]for v,u in zip(V,U)];U=[u[u>0]for u in U]
 # Configuration table uses one actual multiset per row; oracle obtained by real/int highest slots with capacities.
 def best(y):
  A=[];vals=[]
  for v,u,n in zip(V,U,q):
   w=v@y;ix=np.argsort(w)[::-1];uu=u[ix];w0=np.cumsum(uu)-uu;sel=w0<n;ii=ix[sel];mult=np.minimum(uu[sel],n-w0[sel]);A.append(mult@v[ii]);vals.append(mult@w[ii])
  return A,vals
 zz=[]
 for j,a in enumerate(best(np.zeros(m,dtype='int64'))[0]):r=np.zeros(m+g);r[:m]=a;r[m+j]=-1;zz.append(r)
 bnd=[(0,1)]*m+[(None,None)]*g;c=np.r_[-d,np.ones(g)];eq=np.r_[np.ones(m),np.zeros(g)][None,:];deadline=time.monotonic()+seconds
 for it in range(itmax):
  if time.monotonic()>deadline:break
  z=linprog(c,A_ub=np.asarray(zz),b_ub=np.zeros(len(zz)),A_eq=eq,b_eq=[1.],bounds=bnd,method='highs',options={'threads':1}); 
  if not z.success:return
  y=np.maximum(0,z.x[:m]);aa,vals=best(y);err=np.array(vals)-z.x[m:];sg=y@d-sum(vals)
  if sg>1e-9:
   for scale in (100000,100000000):
    w=np.rint(scale*y).astype('int64');assert w.min()>=0
    vv=best(w)[1]
    if sum(map(int,vv))<int(w@d):return ['p',[[int(i),int(w[i])]for i in np.flatnonzero(w)]]
  bad=np.flatnonzero(err>1e-8)
  if not len(bad):return
  for j in bad:r=np.zeros(m+g);r[:m]=aa[j];r[m+j]=-1;zz.append(r)
def run(f,dr,seconds,N):
 J=get(f);dr=Path(dr);dr.mkdir(exist_ok=True,parents=True);K=[]
 for k in range(len(J['profiles'])):
  fd=dr/f'case{k:04d}.json'
  if not fd.exists()or json.loads(fd.read_text())['st']=='open':K.append(k)
 r=np.random.default_rng(4019);r.shuffle(K);print('start',len(K),'limited',N,flush=True)
 for j,k in enumerate(K[:N]):
  z=cmpcase(J,k,seconds=seconds)
  if z:
   fd=dr/f'case{k:04d}.json';tmp=fd.with_suffix('.skinny');tmp.write_text(json.dumps(dict(st='NO',tree=z),separators=(',',':')));os.replace(tmp,fd)
  if j%30==0:print(k,bool(z),flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],float(sys.argv[3]),int(sys.argv[4]))
