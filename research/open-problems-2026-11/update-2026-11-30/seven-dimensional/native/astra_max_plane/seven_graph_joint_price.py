"""Exact pricing accepts only integer replays; decimals are proposals. A cutoff-incomplete graph cannot be globally excluded.
Read a catalog of all augmented max rows above harmonic threshold (and cut wedge), index bitsets via native C++ helper."""
import os,sys,subprocess,numpy as np,json,warnings
from pathlib import Path
from scipy.optimize import linprog,milp,LinearConstraint,Bounds
from collections import Counter
from itertools import combinations
import ctypes
LIB=ctypes.CDLL('/tmp/s7price.so');lib=LIB.seven_price;lib.argtypes=[ctypes.c_int]+[ctypes.c_void_p]*3;lib.restype=None
TABS=np.unpackbits(np.arange(256,dtype=np.uint8).reshape(-1,1),axis=1,bitorder='little').astype('int32').T
def rowvals(A,foo):
 y=np.r_[0,foo].astype('int32').reshape(16,8);tab=np.ascontiguousarray(y@TABS,dtype='int32');out=np.empty(len(A),dtype='int32');assert sum(map(abs,foo))<2**30;lib(len(A),A.ctypes.data,tab.ctypes.data,out.ctypes.data);return out
def unpack(A):return np.unpackbits(A,axis=1,bitorder='little')[:,1:]
P=Path(__file__).parent;warnings.filterwarnings('ignore');edges=list(combinations(range(8),2));masks=range(1,128);cut=np.array([[((s>>i)^(s>>j))&1 for i,j in edges]for s in masks],dtype=np.int8);dt=np.dtype([('h','<u8',(2,)),('v','i1',(9,)),('cost','<i2'),('pad','u1')]);assert dt.itemsize==28
class Price:
 def __init__(self,path,mw):
  self.mw=mw;self.sub=subprocess.Popen(['/tmp/s7price','query',path,str(mw)],stdin=-1,stdout=-1,text=True);self.C=np.memmap(path,dtype=dt,mode='r');self.count=0
 def load(self,g,k,m):
  self.sub.stdin.write(f'{g} {k} {m}\n');self.sub.stdin.flush();v=self.sub.stdout.readline();lb,n,all=map(int,v.split());js=np.fromstring(self.sub.stdout.readline(),dtype=np.int64,sep=' ');assert len(js)==n;C=self.C[js];A=np.ascontiguousarray(C['h']).view(np.uint8).reshape(n,16);return bool(all),C,A
 def solve(self,g,k,m,sec,num,rng,saved):
  complete,C,A0=self.load(g,k,m);ec=[i for i in range(28)if g>>i&1];t=m-len(ec);d0=np.maximum(0,k-cut[:,ec].sum(axis=1));idx=np.flatnonzero(d0);d=d0[idx];A=A0;nc=len(C);ids=np.arange(nc);proof=[];lpval=0.;hist=[]
  if nc==0:return complete,'empty',[]
  for run in range(num):
   n=len(A);unc=np.array(d>=1);target=d.astype(float)if not run else d+rng.normal(0, [.05,.1,.2,.6,.3,.1][(run-1)%6],size=len(d));target=np.maximum(.01,target)
   J=rng.choice(n,min(n,450),replace=False);y=None
   for it in range(45):
    z=linprog(-target,A_ub=unpack(A[J])[:,idx],b_ub=np.ones(len(J)),bounds=(0,1.),options=dict(threads=1,presolve=True));
    if not z.success:break
    y=z.x;yy=np.zeros(127,dtype=np.int32);yy[idx]=np.rint(y*1000000).astype('int32');val=rowvals(A,yy).astype(float)/1000000;M=val.max();
    if M<=1.0000001:break
    K=np.argpartition(-val,min(n-1,48))[:min(48,n)];K=K[val[K]>1.00000001];J0=np.union1d(J,K)
    if len(J0)==len(J):break
    J=J0
   if y is None:continue
   # Native pointwise integer multiply, optionally cross-check int64 bounds.
   w=np.rint(y*10**6).astype(np.int64);w0=np.zeros(127,dtype='int32');w0[idx]=w;score=rowvals(A,w0);Q=int(score.max());S=int(d@w);assert Q>0 and S<2**64-1
   wfull=np.zeros(127,dtype=int);wfull[idx]=w;proof.append(wfull.tolist());lpval=max(lpval,S/Q)
   if S>t*Q:
    saved[g]=dict(cut=g,k=k,m=m,complete=complete,rows=proof,counts=hist);return complete,'intduAL', [nc,len(A),lpval]
   keep=np.flatnonzero(score>=S-(t-1)*Q);hist.append(len(keep));ids=ids[keep];A=A[keep];
  n=len(A)
  if os.environ.get('SEVEN_PACK') and n<20000:
   f=Path(os.environ['SEVEN_PACK']);f.mkdir(parents=True,exist_ok=True);np.savez_compressed(f/f'g{g}.npz',remainder=t,req=d0,v=C[ids]['v'],bits=A,weights=np.array(proof,dtype=np.int32),complete=complete)
  if n>2500 or sec==0:return complete,'open',[nc,n,lpval]
  A=unpack(A)[:,idx];Z=np.vstack([A.T,np.ones(n)]);lo=[*d,t];hi=[np.inf]*len(d)+[t];z=milp(rng.random(n)*.01,integrality=np.ones(n),bounds=Bounds(0,t),constraints=LinearConstraint(Z,lo,hi),options=dict(threads=1,time_limit=sec,mip_rel_gap=1.,random_seed=g%99991))
  if z.x is None:return complete,'milp'+str(z.status),[nc,n,lpval]
  x=np.rint(z.x).astype(int);assert np.all(A.T@x>=d)and x.sum()==t;out=[dict(den=1,mult=1,normal=[int(i in edges[j])for i in range(7)])for j in ec]
  for j in np.flatnonzero(x):
   v=list(map(int,C[ids[j]]['v']));out.append(dict(den=v[0],mult=int(x[j]),normal=v[1:8]));assert sum(v[1:])==2*v[0]
  QQ=[sum(r['mult']for r in out if sum(v for i,v in enumerate(r['normal'])if s>>i&1)==r['den'])for s in range(128)];assert QQ[0]==0 and min(QQ[1:])>=k;I=dict(n=7,k=k,m=m,g=g,planes=out);(P/'certificate_examples'/f'small7_k{k}_m{m}_jointprice.json').write_text(json.dumps(I,separators=(',',':'))+'\n');print('YES',g,Counter(QQ[1:]),flush=True);return complete,'YES',[nc,n,lpval]
if __name__=='__main__':
 k,m,lo,hi,mw,sec,num,seed=map(int,sys.argv[1:9]);fn=sys.argv[9];gs=[int(s.split()[0])for s in Path(fn).read_text().splitlines()if lo<=int(s.split()[1])<=hi];PZ=Price('/tmp/s7cost'+str(mw)+'.bin',mw);rng=np.random.default_rng(seed);rng.shuffle(gs);saved={};out=Path(sys.argv[10])
 for g in gs:
  ok,st,z=PZ.solve(g,k,m,sec,num,rng,saved);print(g,g.bit_count(),('all'if ok else 'partial'),st,z,flush=True)
  if g in saved:out.write_text(json.dumps(saved,separators=(',',':'))+'\n')
  if st=='YES':break
