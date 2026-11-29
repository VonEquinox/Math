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
  e=g.bit_count()
  if e<7:
   for ep in range(21):
    if(g>>ep)&1:
     y=(im[ids]>>ep)&1;plusrows.append(y);r.append(7-e)
  sw=weights[ids]
  for t in range(17,40):
   val=2-(sw<=t).astype(np.int16)-((sw<60)&(sw<=79-t)).astype(np.int16)
   if val.min(initial=2)>=2:continue
   plusrows.append(val);r.append(2*h-2)
  plusrows.append((sw==60).astype(np.int16));r.append(h-2)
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
from itertools import combinations
E=list(combinations(range(7),2));tr=[sum(1<<E.index(x)for x in combinations(z,2)) for z in combinations(range(7),3)];done={int(l.split()[0])for l in open('six7-feas0.log')if ' cert 1 'in l};V=[x for x in range(1,128)if x.bit_count()<=3];levels=np.array([(10,2,1)[x.bit_count()-1]for x in V],np.int16);weights=rawA.astype(np.int16)@levels;im=np.zeros(len(masks),np.int32)
for l in open('conditional-cut-impact.dat'):
 j,m=map(int,l.split());im[j]=m
dest=P/'cut7-new';dest.mkdir(exist_ok=True);xs=open('cut7-new.in','w')
for i,(g,h,off,n,d) in enumerate(G):
 if i in done or any(g&z==z for z in tr) or g.bit_count()>10:continue
 old=np.load(P/f'six7-col1/g{i}.npy');ids=old[weights[old]>=17];new,hist=compute(i,ids,True);np.save(dest/f'g{i}.npy',new);print(i,len(new),*new,file=xs,flush=True);print(i,g.bit_count(),len(old),'->',len(new),hist[-1:] or '',flush=True)
