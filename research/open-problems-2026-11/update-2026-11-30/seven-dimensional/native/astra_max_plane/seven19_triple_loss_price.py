from seven19_triple_loss_lift import *
import ctypes,json,os,time
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
def solve(ty,dr,lo=0,hi=180,one=0):
 dr=Path(dr);A=atlas(dr/f'{ty}.bin');L=np.array(templates(),dtype=int);K=ctypes.CDLL(str(dr/'price.so'));best=np.empty(65536,dtype='i');ix=best.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];P=lambda a:a.ctypes.data_as(I)
 def oracle(y):
  y=np.array(y,dtype='i');assert y.shape==(132,) and min(y)>=0 and max(y)*132<1.5e9
  K.price(P(A),len(A),P(y),P(best),P(ix))
 price={}
 hits=0;cache=dr/f'{ty}.cache';out=dr/f'{ty}.priced';out.mkdir(exist_ok=True);pool=set(np.where(A['trig']>=0)[0]);pool.update(json.load(open(cache))if cache.exists()else[])
 Y=[np.array(json.load(open(f)),dtype='i') for f in sorted(out.glob('*.json'))]
 for y in Y:
  oracle(y);pool.update(map(int,ix[best>=0]))
 C0=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype=np.int32);d=np.r_[7-sum(((s0>>i)^(s0>>j))&1 for i,j in C0),[3]*5]
 def vectors(ids):
  R=A[ids];M=np.unpackbits(R['mask'].copy().view(np.uint8).reshape(-1,16),axis=1,bitorder='little')[:,1:].astype(np.int8);return np.c_[M,*[(R['trig']==j)for j in range(3)],R['off']&1,(R['off']>>1)&1]
 def check(y):
  oracle(y);return d@y-best[L].astype('int64').sum(axis=1)
 done=set()
 for y in Y:done.update(map(int,np.where(check(y)>0)[0]))
 oracle(np.ones(132,dtype='i'));pool.update(map(int,ix[best>=0]));startlen=len(Y)
 for t in range(lo,hi):
  if t in done:continue
  ts=time.monotonic();F,count=np.unique(L[t],return_counts=True);look={s:j for j,s in enumerate(F)}
  for it in range(int(os.environ.get('TRIPLE_IT','125'))):
   ids=np.array(sorted(pool),dtype=int);ids=ids[np.isin(A['base'][ids],F)];X=vectors(ids);G=np.array([look[s] for s in A['base'][ids]]);n=len(G);Q=G[:,None]==np.arange(len(F));aa=np.c_[-X.T,-np.ones(132)];qe=np.c_[Q.T,np.zeros(len(F))];s=linprog(np.r_[np.zeros(n),1.],A_ub=csc_matrix(aa),b_ub=-d,A_eq=csc_matrix(qe),b_eq=count,bounds=(0,None),method='highs',options={'presolve':True})
   if not s.success:print('solver error',s.status,s.message,flush=True);break
   if s.fun<1.e-8:print(t,'fractionally feasible',it,n,time.monotonic()-ts,flush=True);break
   y=np.maximum(0,np.rint(-s.ineqlin.marginals*2e6)).astype('i');gap=check(y);kk=sorted(set(np.where(gap>0)[0])-done);done.update(kk);nr=len(pool);pool.update(map(int,ix[best>=0]))
   if kk:
    (out/f'{len(Y):05d}.json').write_text(json.dumps(y.tolist(),separators=(',',':')));Y.append(y);print('new price',t,it,'fractional price slack',s.fun,'certificates',len(kk),'cumulative',len(done),'min gap',min(gap[kk]),flush=True)
   if t in done:break
   if len(pool)==nr:print('no new appropriate columns',t,it,s.fun,int(gap[t]),flush=True);break
  else:print('iter cap',t,it,n,'primal slack',s.fun,'gap',int(gap[t]),flush=True)
  if t%3==0:cache.write_text(json.dumps(sorted(map(int,pool)),separators=(',',':')))
  if one:break
 cache.write_text(json.dumps(sorted(map(int,pool)),separators=(',',':')));print('exact separated',len(done),'of 180, new prices',len(Y)-startlen,'pool',len(pool),flush=True)
if __name__=='__main__':solve(sys.argv[1],sys.argv[2],*map(int,sys.argv[3:]))
