"""Generate optional numerical search directions only. Every used pruning inequality
or variable cap is checked against exact input rows with nonnegative integer dual."""
import numpy as np,sys,time,os
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from pathlib import Path
P=Path(__file__).resolve().parent;k=int(sys.argv[1]);M={7:18,8:20,10:25}[k]
base=P/f'six{k}';p=base.with_suffix('.parts')
masks=np.fromfile(P/'nonedge.bin','<u8');rawA=np.array([(masks>>i)&1 for i in range(63)],dtype=np.int8).T.copy()
idsall=np.memmap(base.with_suffix('.cols'),dtype='<i4',mode='r')
idse=idsall[0:0]
G=[];off=0
for line in base.with_suffix('.graphs').open():
 i,g,E,S,n,*d=map(int,line.split());G.append((g,M-E,off,n,np.array(d)));off+=n
assert off==len(idsall)
part=[tuple(map(int,ln.split())) for ln in p.open()]
def compute(i,ids,qt=False):
 g,h,_,_,d=G[i];n=len(ids)
 if not n:return ids,[]
 # Include only tight and near-tight contraction capacities, plus pointwise demands.
 active=np.where(d>0)[0];A=rawA[np.ix_(ids,active)].astype('int16');r=d[active].tolist();plusrows=[]
 if qt:
  mh=masks[ids]
  for em,rch,cap,b in part:
   room=cap-(g&em).bit_count()
   if not 0<room<=min(2,h-1):continue
   Q=(mh&np.uint64(rch))!=0
   if not Q.all():
    plusrows.append(Q);r.append(h-room)
  if plusrows:A=np.concatenate((A,np.stack(plusrows,axis=1).astype('int16')),axis=1)
 r=np.array(r,int);set0=np.arange(len(ids));hist=[]
 for it in range(4):
  T=A[set0];n=len(T);nn=len(r);tr=np.unique(np.r_[np.arange(min(40,n)),np.argmax(T,axis=0),np.argsort(-T.sum(1))[:min(60,n)]]);sol=None
  for j in range(60): # use column generation; exact score always checked on all.
   res=linprog(-r,A_ub=T[tr],b_ub=np.ones(len(tr)),bounds=(0,1),method='highs')
   if res.x is None:break
   sol=res.x;score=T@sol
   bad=np.nonzero(score>1+1e-7)[0]
   if not len(bad):break
   jj=bad[np.argsort(-score[bad])[:min(len(bad),55)]]
   tr=np.unique(np.r_[tr,jj,bad[np.linspace(0,len(bad)-1,min(35,len(bad)),dtype=int)]])
  if sol is None:break
  v=np.maximum(0,np.rint(sol*1000000)).astype(np.int64);assert v.max(initial=0)<=1000001 and len(r)*1000001*26<2**63
  w=T@v;C=int(w.max());z=int(r@v);gap=h*C-z
  keep=(w>=z-(h-1)*C) if gap>=0 else np.zeros(n,dtype=bool)
  hist.append((n,C,z,int(keep.sum())))
  nxt=set0[keep]
  if len(nxt)==len(set0) or not len(nxt):set0=nxt;break
  set0=nxt
 return ids[set0],hist
if __name__=='__main__':
 mode=int(sys.argv[2]) if len(sys.argv)>2 else 0;nref=len(G);root=P/f'six{k}-col{mode}';root.mkdir(exist_ok=True)
 for i in range(nref):
  path=root/f'g{i}.npy'
  if path.exists():continue
  g,h,off,n,d=G[i];t=time.monotonic();ids=idsall[off:off+n] if mode==0 else np.load(P/f'six{k}-col{mode-1}/g{i}.npy')
  new,hi=compute(i,ids,mode>=1);np.save(path,new)
  print(i,'budget',h,'before',len(ids),'left',len(new),'diagnostics',[(v[3],round((h*v[1]-v[2])/max(1,v[1]),4)) for v in hi],'sec',round(time.monotonic()-t,3),flush=True)
