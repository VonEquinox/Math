"""Search exact dual separating full 4D minimum templates from a 6D/18-row sevenfold double contraction with an extra noncut loss. Only explicitly integer recomputed costs may count as NO."""
from six18_double_loss_sources import *
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from pathlib import Path
import json,ctypes,os,time
def run(ty,dr):
 dr=Path(dr);L=np.array(temps(Path(__file__).resolve().parent/'certificate_examples/four15_ten_cut_full_representatives.json'),dtype=int);W,pat,T,E,b=native(ty);s0=np.arange(1,64,dtype=int);D=np.r_[7-sum((s0>>i^s0>>j)&1 for i,j in E),[5,6,6]];wanted=set(L.ravel());keep=np.isin(pat,list(wanted));L2=np.c_[np.zeros(len(L),dtype=int),L];allpat=np.r_[pat[keep],np.zeros(len(W),dtype=int)];H=np.r_[W[keep],W&~b];flags=np.r_[T[keep],T].astype(np.int8);M=np.unpackbits(H[:,None].view('u1'),axis=1,bitorder='little')[:,1:];off=len(W[keep]);net=0;P={k:np.flatnonzero(allpat==k)for k in set(allpat.tolist())};ma=np.zeros(65536,dtype=int);Y=[];D0=set();cache=dr/f'{ty}-6d-shared';cache.mkdir(exist_ok=True);past=[json.load(open(f))for f in sorted(cache.glob('y*.json'))];pool=set()
 def oracle(y):
  # 8 byte subset sums, source split solely for row-specific prescribed four-shadow and the unknown erased vanisher.
  w=np.r_[0,y[:63]];B=np.zeros((8,256),dtype=np.int32);i0=np.arange(256,dtype=np.int32)
  for j in range(8):
   for i in range(8):B[j]+=w[8*j+i]*((i0>>i)&1)
  h=H.view('u1').reshape(-1,8);price=sum(B[j,h[:,j]]for j in range(8))+flags@y[63:];ind=[]
  for k,idx in P.items():
   if not len(idx):continue
   u=idx[int(np.argmax(price[idx]))];ma[k]=price[u];ind.append(int(u))
  pool.update(ind);return y@D-ma[L2].sum(axis=1)
 for y in past:D0|=set(np.where(oracle(np.array(y,dtype=np.int32))>0)[0])
 oracle(np.ones(66,dtype=np.int32));Y=past;HNO=0;cost=time.monotonic()
 for tt in range(len(L)):
  if tt in D0:continue
  F,cnt=np.unique(L2[tt],return_counts=True);look={k:j for j,k in enumerate(F)}
  for it in range(180):
   ids=np.array(sorted(pool),dtype=int);ids=ids[np.isin(allpat[ids],F)];xx=np.c_[M[ids],flags[ids]];gg=np.array([look[k]for k in allpat[ids]]);nn=len(gg);eq=np.c_[(gg[:,None]==np.arange(len(F))).T,np.zeros(len(F))];aa=np.c_[-xx.T,-np.ones(66)];r=linprog(np.r_[np.zeros(nn),1.],A_ub=csc_matrix(aa),b_ub=-D,A_eq=csc_matrix(eq),b_eq=cnt,bounds=(0,None),method='highs',options={'presolve':True});assert r.success
   if r.fun<1e-7:HNO+=1;break
   y=np.maximum(0,np.rint(-r.ineqlin.marginals*2e6)).astype(np.int32);gap=oracle(y);hit=set(np.where(gap>0)[0])-D0
   if hit:
    (cache/f'y{len(Y):05d}.json').write_text(json.dumps(y.tolist(),separators=(',',':')));Y.append(y);D0|=hit;print('exact solved',ty,tt,len(D0),'new',len(hit),'time',round(time.monotonic()-cost,1),flush=True)
   if tt in D0:break
  if tt%100==99:print('survey',tt,len(D0),HNO,flush=True)
 print('native complete',len(D0),'of',len(L),'relaxed feasible',HNO,flush=True)
if __name__=='__main__':run(*sys.argv[1:])
