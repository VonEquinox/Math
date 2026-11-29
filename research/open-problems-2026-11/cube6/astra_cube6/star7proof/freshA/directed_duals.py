"""Stronger integer column pruning / small targeted weight tests within a fixed
type profile, using nonzero supporting directions even in fractional interior."""
from pathlib import Path
import sys,numpy as np,time
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
P=Path(__file__).parent;pre=sys.argv[1];inp=sys.argv[2];out=sys.argv[3];rounds=int(sys.argv[4])
raw=np.fromfile(P/'nonedge.bin','<u8');A=np.stack([(raw>>i)&1 for i in range(63)],axis=1).astype(np.int32)
V=[s for s in range(1,128) if s.bit_count()<=3];layer=np.array([s.bit_count() for s in V]);dmd={}
for l in (P/f'{pre}.graphs').open():
 g,_,e,ord,n,*d=map(int,l.split());dmd[g]=np.array(d,np.int32)
def dom(g,o,types,ct,cols):
 d=dmd[g];co=0;yb=[];n=len(cols);active=np.where(d>0)[0];rng=np.random.default_rng(g*1000003+o)
 for epoch in range(3):
  if not cols:break
  groups=np.concatenate([np.repeat(i,len(z)) for i,z in enumerate(cols)]);ids=np.concatenate(cols);ar=A[ids];vals=ar[:,active];nc=len(active)
  rr=np.arange(len(ids));Z=np.zeros((len(ids),n),np.int8);Z[rr,groups]=-1
  X=csr_matrix(np.column_stack((vals,Z)));objective=np.r_[-d[active],ct];off=np.cumsum([0]+[len(z) for z in cols[:-1]])
  scenarios=[]
  gap0=ct@np.stack([A[z].max(axis=0) for z in cols])-d
  if epoch==0:scenarios.append(([],True))
  order=sorted(active,key=lambda p:(int(gap0[p]),-int(d[p]),rng.random()))
  for k in range(max(1,rounds//(epoch+1))):
   if k%3==2:mandatory=list(rng.choice(active,size=min(3,len(active)),replace=False))
   elif k%3==1:mandatory=[order[(2*k+epoch)%len(order)]]
   else:mandatory=[order[(k+epoch)%len(order)]]
   scenarios.append((mandatory,False))
  keep=np.ones(len(ids),dtype=bool)
  for mandatory,fn in scenarios:
   lb=[(0,1) if i not in mandatory else (1,1) for i in active]+[(0,None)]*n
   z=linprog(objective,A_ub=X,b_ub=np.zeros(len(ids)),A_eq=np.r_[np.ones(nc),np.zeros(n)][None,:] if fn else None,b_eq=[1.] if fn else None,bounds=lb,method='highs')
   if z.x is None:continue
   v=np.maximum(0.,z.x[:nc]);mx=max(v,default=0)
   if mx<=1e-12:continue
   w0=v/mx;y=np.zeros(63,np.int32);y[active]=np.rint(w0*100000).astype(np.int32)
   assert 0<=int(y.min())<=int(y.max())<=100001 and 63*100001*25<2**31
   ws=ar@y;ma=np.maximum.reduceat(ws,off);sp=int(ct@ma-d@y)
   if sp<0:return [],yb
   mask=ws>=ma[groups]-sp
   if not mask.all():co+=1
   keep &= mask
   for scale in (1,2,3):
    yy=np.zeros(63,np.int16);yy[active]=np.rint(scale*w0).astype(np.int16)
    # Optimize nonnegative values modulo adding constant separately on each layer;
    # per-layer excess totals are fixed and the actual small-integer moment
    # verifier takes their contribution into account.
    for L in (1,2,3):yy[layer==L]-=int(yy[layer==L].min())
    key=tuple(int(v) for v in yy)
    if key not in yb and max(key):yb.append(key)
  if keep.all():break
  new=[z[keep[k:k+len(z)]] for z,k in zip(cols,off)]
  if not all(map(len,new)):return [],yb
  cols=new
 return cols,yb
fo=(P/out).open('w');fy=(P/(out+'.weights')).open('w');n0=nt=old=new=0
for l in (P/inp).open():
 z=list(map(int,l.split()));g,o,n=z[:3];m=3+3*n;cols=[];ty=[];cs=[]
 for i in range(n):
  t,c,q=z[3+3*i:6+3*i];ty.append(t);cs.append(c);cols.append(np.array(z[m:m+q],np.int32));m+=q
 old+=sum(map(len,cols));cc,ys=dom(g,o,ty,np.array(cs,np.int32),cols);n0+=1
 if cc:
  h=[g,o,n];j=[]
  for t,c,v in zip(ty,cs,cc):h.extend([t,c,len(v)]);j.extend(map(int,v))
  print(*h,*j,file=fo);print(g,o,len(ys),file=fy)
  for y in ys:
   print(*(sum(1<<i for i,v in enumerate(y) if v>=k) for k in (1,2,3)),file=fy)
  nt+=1;new+=sum(map(len,cc))
 if n0%25==0:fo.flush();fy.flush();print(n0,'retained',nt,'columns',old,new,flush=True)
print('TOTAL',n0,'retained',nt,'columns',old,new)
