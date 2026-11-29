"""Batched separation for arbitrary (not necessarily normalized) original vanisher: the 13 other slots preserve their full-rank 4D traces on maximal extension; the unstructured vanisher is dominated by any noncut-normalized source with its 15 four-base points erased, including sources with nonempty original shadow."""
from seven19_triple_loss_lift import *
import ctypes,json,subprocess,time,os
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
def work(ty,dr):
 dr=Path(dr);M=atlas(dr/f'{ty}.bin');L=np.array(templates(),dtype=int);K=ctypes.CDLL(str(dr/'price.so'));best=np.empty(65536,dtype='i');ix=best.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];P=lambda a:a.ctypes.data_as(I)
 def oracle(y):
  assert y.dtype==np.int32 and y.shape==(132,) and min(y)>=0 and max(y)*132<1.5e9;K.price(P(M),len(M),P(y),P(best),P(ix))
 C0=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype=np.int32);d=np.r_[7-sum(((s0>>i)^(s0>>j))&1 for i,j in C0),[3]*5]
 def vectors(R):return np.c_[np.unpackbits(R['mask'].copy().view(np.uint8).reshape(-1,16),axis=1,bitorder='little')[:,1:].astype(np.int8),*[(R['trig']==j)for j in range(3)],R['off']&1,(R['off']>>1)&1]
 def vh(v):
  _,sig,den,*tail=v;a=tail[:8];b1,b2=tail[8:];of=0
  for k,(i,j) in enumerate(C0[3:]):
   aa=[a[i]+a[j]]+[a[z] for z in range(8)if z not in(i,j)]
   if sorted(aa)==[0]*5+[den]*2:of|=1<<k
  return np.array([((b1,b2),sig,0,-1,of,(den,*a),(0,0,0))],dtype=dt)
 dd=dr/f'{ty}-virtual';dd.mkdir(exist_ok=True);old=dr/f'{ty}-y';ys=[list(map(int,l.split()))for l in old.read_text().splitlines()[1:]];mx=[list(map(int,l.split()))for l in old.with_suffix('.max').read_text().splitlines()];assert len(ys)==len(mx);Q0=dd/'all.json';
 if Q0.exists():D=json.loads(Q0.read_text());ys,mx=D['y'],D['m']
 US={};done=set();pool=set(json.loads((dr/f'{ty}.cache').read_text()));pool.update(map(int,np.where(M['trig']>=0)[0]))
 def ingest(yp,row):
  y=np.array(yp,dtype='i');oracle(y);r=vh(row);assert int((vectors(r)[0]*y).sum())==row[0];US[tuple(row[1:])]=r;assert row[0]>=best[0];best[0]=row[0];gap=d@y-best[L].astype('int64').sum(axis=1);done.update(map(int,np.where(gap>0)[0]))
 for w,v in zip(ys,mx):ingest(w,v)
 for wave in range(15):
  if len(done)==180:break
  print('wave',wave,'certified true',len(done),'supplement vanisher pool',len(US),flush=True);subset=set(done);waves=[];S=np.concatenate(list(US.values()));SX=vectors(S);feas=[]
  for t in range(180):
   if t in subset:continue
   F,count=np.unique(L[t],return_counts=True);look={s:j for j,s in enumerate(F)}
   for it in range(30):
    ids=np.array(sorted(pool),dtype=int);ids=ids[np.isin(M['base'][ids],F)];X=np.r_[vectors(M[ids]),SX];G=np.array([look[s]for s in M['base'][ids]]+[look[0]]*len(S));n=len(G);Q=G[:,None]==np.arange(len(F));aa=np.c_[-X.T,-np.ones(132)];qe=np.c_[Q.T,np.zeros(len(F))];s=linprog(np.r_[np.zeros(n),1.],A_ub=csc_matrix(aa),b_ub=-d,A_eq=csc_matrix(qe),b_eq=count,bounds=(0,None),method='highs',options={'presolve':True});assert s.success
    if s.fun<1.e-7:feas.append(t);break
    y=np.maximum(0,np.rint(-s.ineqlin.marginals*2e6)).astype('i');oracle(y);pool.update(map(int,ix[best>=0]));best[0]=max(best[0],(SX@y).max());gap=d@y-best[L].astype('int64').sum(axis=1);lk=set(map(int,np.where(gap>0)[0]))-subset
    if lk:waves.append(y.tolist());subset|=lk
    if t in subset:break
  if not waves:print('no new candidate; relaxed feasible',feas,flush=True);break
  fn=dd/'jobs';fn.write_text(str(len(waves))+'\n'+'\n'.join(' '.join(map(str,y))for y in waves)+'\n');subprocess.run([dr/'anyhole',dr/f'{ty}.in',fn,dd/'results'],check=True);RR=[list(map(int,s.split()))for s in(dd/'results').read_text().splitlines()];before=len(done)
  for w,v in zip(waves,RR):ingest(w,v)
  ys+=waves;mx+=RR;Q0.write_text(json.dumps(dict(y=ys,m=mx),separators=(',',':')));print('post native complete',ty,len(done),'new',len(done)-before,'total prices',len(ys),'sample feasible',len(feas),flush=True)
 print('all certified',ty,len(done),'of 180',sorted(set(range(180))-done),flush=True)
if __name__=='__main__':work(*sys.argv[1:])
