from pathlib import Path
from functools import lru_cache
from fractions import Fraction
from collections import Counter
from itertools import combinations
import time,sys,json,argparse,math
import numpy as np
from scipy.optimize import linprog,milp,LinearConstraint,Bounds
from scipy.sparse import csc_matrix
p=Path(__file__).parent
S=[m for m in range(1,128) if m.bit_count()<=3]
edges=[(1<<i)|(1<<j) for i,j in combinations(range(7),2)]
masks=np.fromfile(p/'nonedge.bin',dtype='<u8')
A=np.asarray([(masks>>j)&1 for j in range(63)],dtype=np.int8).T.copy()
def partition_rows():
 Q=[]
 def go(blocks,i):
  if i==7:
   b=len(blocks)
   if b<3 or b>6:return
   hit=sum(1<<j for j,s in enumerate(S) if all(not(s&t) or (s&t)==t for t in blocks))
   z=sum(1<<ie for ie,e in enumerate(edges) if any((e&t)==e for t in blocks))
   Q.append((hit,z,{3:5,4:3,5:2,6:1}[b]));return
  for ix in range(len(blocks)):go(blocks[:ix]+[blocks[ix]|(1<<i)]+blocks[ix+1:],i+1)
  go(blocks+[1<<i],i+1)
 go([1],1);return Q
parts=partition_rows()
def initial(g,project=True):
 survive=np.ones(len(masks),bool);rema=[]
 for q,maskE,b in parts:
  free=b-(maskE&g).bit_count()
  if free<0:raise SystemExit('disallowed graph')
  if free==0 and project:survive &= ((masks & np.uint64(q))!=0)
  if 0<free<11-g.bit_count():rema.append((q,free))
 r=np.maximum(np.array([4-sum((e&s).bit_count()==1 for k,e in enumerate(edges) if g>>k&1) for s in S]),0)
 return np.flatnonzero(survive),r,rema
def dual(ind,r,pret):
 if not len(ind):return None
 mat=A[ind];seed=np.flatnonzero(mat.sum(axis=1)>=21)
 if len(seed)>2500:seed=seed[:1000]
 J=np.unique(np.r_[seed,pret,np.arange(min(len(mat),20))]).astype(int)
 obj=-r
 for t in range(70):
  z=linprog(obj,A_ub=mat[J],b_ub=np.ones(len(J)),bounds=(0,1),method='highs')
  if z.x is None:return None
  price=z.x;cost=mat@price
  bad=np.flatnonzero(cost>1.000001)
  if not len(bad):return price
  # add top violated and a geographically spread sample
  jj=bad[np.argsort(-cost[bad])[:90]]
  J=np.unique(np.r_[J,jj,bad[np.linspace(0,len(bad)-1,min(50,len(bad)),dtype=int)]])
 return price
def filt(ind,r,n,doses=3):
 history=[];yout=None
 for ii in range(doses):
  if not len(ind):return ind,history,None
  y=dual(ind,r,[]);v=np.rint(100000*y).astype(np.int64);va=A[ind]@v;C=int(max(va));gap=n*C-int(r@v);num=len(ind)
  if C==0 and gap==0:return ind,history,None
  j=ind[va>=C-gap] if gap>=0 else np.array([],int)
  history.append((num,int(C),int(gap),len(j),tuple(int(x) for x in v)))
  yout=v;ind=j
  if len(j)==num:break
 return ind,history,yout
def sol(id,g,ind,r,h,extra,lim):
 if not len(ind):return 2,None
 # all projection capacities (safe, retained separately as necessary side restrictions)
 cells=[];b=[]
 for q,f in extra:
  d=~((masks[ind]&np.uint64(q))!=0);c=int(d.sum())
  if c<1 or f>=h:continue
  cells.append(d);b.append(f)
 mat=np.vstack((A[ind].T,np.ones(len(ind)),*(cells if cells else [])))
 low=np.r_[r,h,np.zeros(len(b))];hi=np.r_[np.full(63,np.inf),h,b]
 res=milp(np.zeros(len(ind)),integrality=np.ones(len(ind)),bounds=Bounds(np.zeros(len(ind)),np.full(len(ind),h)),constraints=LinearConstraint(csc_matrix(mat),low,hi),options=dict(time_limit=lim))
 if res.x is not None:
  xs=[(ind[j],int(z)) for j,z in enumerate(np.rint(res.x).astype(int)) if z]
  give=Counter();planeidx=dict(xs)
  for j,ln in enumerate((p/'nonedge_planes.txt').open()):
   if j not in planeidx:continue
   d,*v=map(int,ln.split());give[(d,tuple(v[:6]))]+=planeidx[j]
  for j,e in enumerate(edges):
   if g>>j&1:give[(1,tuple((e>>i)&1 for i in range(6)))]+=1
  cv=[sum(m for (d,v),m in give.items() if sum(v[i] for i in range(6) if s>>i&1)==d) for s in range(64)];assert cv[0]==0 and min(cv[1:])>=4 and sum(give.values())==11
  cert={'n':6,'k':4,'planes':[[d,list(v),m] for (d,v),m in give.items()],'hist':dict(Counter(cv[1:]))};(p/f'graph4-{id}.json').write_text(json.dumps(cert));return res.status,cert
 return res.status,None
if __name__=='__main__':
 pa=argparse.ArgumentParser();pa.add_argument('--lim',type=float,default=0);pa.add_argument('--ids',type=int,nargs='*',default=range(48));op=pa.parse_args()
 rep=np.loadtxt(p/'graphreps.txt',dtype=int)
 for id,g,ec,sz in rep:
  if id not in op.ids:continue
  g=int(g);t=time.monotonic();ind,r,extra=initial(g);ih,hh,y=filt(ind,r,11-ec);print(int(id),int(ec),'counts',len(ind),len(ih),'dual gaps',[(u,round(g/c if c else 0,3),z) for u,c,g,z,v in hh],'sec',round(time.monotonic()-t,3),flush=True)
  (p/f'graph-{id}.audit').write_text(json.dumps({'initial':len(ind),'hist':hh},default=int))
  np.save(p/f'graph-{id}.npy',ih)
  if op.lim and len(ih):
   st,cv=sol(int(id),g,ih,r,11-ec,extra,op.lim);print('MILP',int(id),st,bool(cv),flush=True)
