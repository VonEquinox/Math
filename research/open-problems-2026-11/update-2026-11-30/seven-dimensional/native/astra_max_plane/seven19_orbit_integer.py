"""Exact certificate-producing small orbit count brancher. Highs only suggests nonnegative prices or a branching variable. Every negative node is certified against integer group maxima or an exhausted integral split; a numerical status alone is never NO."""
import numpy as np,json,sys,time,os
from pathlib import Path
from scipy.sparse import csc_matrix,hstack,vstack
from scipy.optimize._highspy import _core as hp
def solve(J,k,deadline):
 groups=J['options'];e,pr=J['profiles'][k];D=np.array(J['target'],dtype=int);p=len(J['layers']);q=np.array([n for i,n in pr]);os0=[np.asarray(groups[str(i)],dtype=np.int8)for i,n in pr]
 if any(not v.size for v in os0):return dict(st='NO',tree=['empty'])
 a=np.concatenate(os0,axis=0);X=np.c_[a,-a[:,:p]].T;d=np.r_[D,-D[:p]-np.array(e)[J['layers']]];m,n=X.shape;gg=np.concatenate([np.full(len(z),j,dtype=int)for j,z in enumerate(os0)]);vv=[np.flatnonzero(gg==j)for j in range(len(q))];hi=q[gg].copy()
 # exact per-type capacity coordinate pruning, including arbitrary integer upper caps on one choice
 for it in range(3):
  if any(not np.any(hi[ids])for ids in vv):return dict(st='NO',tree=['coord'])
  A=np.stack([X[:,ids[hi[ids]>0]].max(axis=1)for ids in vv],axis=1);b=A@q-d
  if min(b)<0:return dict(st='NO',tree=['coord'])
  H=hi.copy()
  for mt,row,ct in zip(A,X,b):
   fee=mt[gg].astype(np.int16)-row;hi=np.minimum(hi,np.where(fee>0,ct//np.maximum(fee,1),100))
  if np.array_equal(hi,H):break
 si=np.flatnonzero(hi);X=X[:,si];gg=gg[si];hi=hi[si];n=len(si);vv=[np.flatnonzero(gg==j)for j in range(len(q))]
 if any(hi[r].sum()<b for r,b in zip(vv,q)):return dict(st='NO',tree=['coord'])
 # Ignore constraints satisfied by the weakest row in every fixed multiplicity group. For repeated remaining inequalities normalized by per-group constants, keep only the strongest lower bound. Full dual indices are recovered below, so public replay remains unchanged.
 mn=np.stack([X[:,ids].min(axis=1)for ids in vv],axis=1);le=[];best={}
 for r in np.flatnonzero(mn@q<d):
  k0=(X[r].astype(np.int16)-mn[r,gg]).tobytes();rhs=int(d[r]-mn[r]@q);u=best.get(k0)
  if u is None or rhs>u[0]:best[k0]=(rhs,int(r))
 le=sorted(j for _,j in best.values());del best
 if not le:le=[0]
 nr=len(le);F=csc_matrix((np.ones(n,dtype=np.float64),(gg,np.arange(n))),shape=(len(q),n));B=hstack([vstack([csc_matrix(X[le],dtype=np.float64),F],format='csc'),csc_matrix(np.r_[np.ones(nr),np.zeros(len(q))][:,None])],format='csc');s=hp._Highs();s.setOptionValue('output_flag',False);s.setOptionValue('threads',1);s.setOptionValue('solver','simplex');s.setOptionValue('presolve','off');lp=hp.HighsLp();lp.num_col_=n+1;lp.num_row_=nr+len(q);lp.col_cost_=np.r_[np.zeros(n),1.];lp.col_lower_=np.zeros(n+1);lp.col_upper_=np.r_[hi,np.inf];lp.row_lower_=np.r_[d[le],q];lp.row_upper_=np.r_[np.full(nr,np.inf),q];lp.a_matrix_.format_=hp.MatrixFormat.kColwise;lp.a_matrix_.start_=B.indptr;lp.a_matrix_.index_=B.indices;lp.a_matrix_.value_=B.data;s.passModel(lp);lo=np.zeros(n,dtype=int);nodes=0;yes=None
 def price(y,lv,hv):
  z=int(d@y);w=X.T@y;v=int(w@lv);rest=hv-lv
  for j,ids in enumerate(vv):
   r=int(q[j]-sum(lv[ids]));od=ids[np.argsort(-w[ids])];uu=rest[od];take=np.minimum(uu,np.maximum(0,r-np.cumsum(uu)+uu));v+=int(take@w[od])
  return v<z
 def run():
  nonlocal nodes,yes
  nodes+=1
  if time.monotonic()>=deadline:return None
  if any(sum(lo[r])>q[j]or sum(hi[r])<q[j]for j,r in enumerate(vv)):return ['sum']
  s.run()
  if s.getModelStatus()!=hp.HighsModelStatus.kOptimal:return None
  r=s.getSolution();x=np.array(r.col_value);ys=np.zeros(m,dtype=float);ys[le]=np.array(r.row_dual)[:nr]
  if x[-1]>1e-7:
   for fac in (1000,1000000,100000000):
    y=np.maximum(0,np.rint(ys*fac)).astype(np.int64)
    if price(y,lo,hi):return ['p',[[int(i),int(y[i])]for i in np.flatnonzero(y)]]
   return None
  x=x[:-1];z=np.rint(x).astype(int);fr=np.abs(x-z)
  if fr.max()<1e-6:
   assert np.all(lo<=z)and np.all(z<=hi)and min(X@z-d)>=0 and np.array_equal(np.bincount(gg,weights=z,minlength=len(q)),q);yes=[[int(si[i]),int(z[i])]for i in np.flatnonzero(z)];return ['yes']
  # Fractional / low-cap variable. Both branches exhaustive; restore the parent bounds before returning.
  sc=fr/(1+0.15*(hi-lo));j=int(np.argmax(sc));a=int(np.floor(x[j]));oldhi=int(hi[j]);oldlo=int(lo[j]);hi[j]=a;s.changeColBounds(j,float(lo[j]),float(hi[j]));h=run();hi[j]=oldhi;s.changeColBounds(j,float(lo[j]),float(hi[j]))
  if yes is not None:return ['yes']
  if h is None:return None
  lo[j]=a+1;s.changeColBounds(j,float(lo[j]),float(hi[j]));v=run();lo[j]=oldlo;s.changeColBounds(j,float(lo[j]),float(hi[j]))
  if yes is not None:return ['yes']
  if v is None:return None
  return ['s',int(si[j]),a,h,v]
 tree=run();return dict(st='yes'or 'open',tree=tree)if False else dict(st='yes'if yes is not None else 'NO' if tree is not None else'open',nodes=nodes,wit=yes,tree=tree if yes is None else None)
if __name__=='__main__':
 J=json.loads(Path(sys.argv[1]).read_text());out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True);sec=float(sys.argv[3]);R=range(len(J['profiles'])) if len(sys.argv)<5 else range(*map(int,sys.argv[4:6]))
 for k in R:
  f=out/f'case{k:04d}.json'
  if f.exists():continue
  z=solve(J,k,time.monotonic()+sec);f.write_text(json.dumps(z,separators=(',',':')));print(k,z['st'],z.get('nodes',0),flush=True)
