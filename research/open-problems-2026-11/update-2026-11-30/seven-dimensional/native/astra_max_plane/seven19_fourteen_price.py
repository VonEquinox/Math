"""Search positive integer joint capacities for each of the complete 4D/16 projected families with fixed candidate cut count; a fractional positive admits further integral branching and never counts as theorem. No expensive dense master matrix."""
from pathlib import Path
from itertools import combinations
import numpy as np,sys,ctypes,json,time,os
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from four15_real_templates import E
def run(ty,dr,template='T14',end=100000,offset=0):
 dr=Path(dr);oo=dr/f'{ty}-{template}-prices';oo.mkdir(exist_ok=True);L=np.load(dr/f'{template}.npy').astype(np.int32);P=lambda a:a.ctypes.data_as(ctypes.c_void_p);K=ctypes.CDLL(str(dr/'price16.so'));K.price.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_void_p];A=np.memmap(dr/f'{ty}16.bin',mode='r',dtype=np.dtype([('mask','<u8',2),('base','<u2'),('flag','<u2')]));best=np.empty(65536,dtype='i');ix=best.copy();C0=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype=int);d=np.r_[7-sum((s0>>i^s0>>j)&1 for i,j in C0),[3]*5,[4]*10]
 pool=set();found=set();ys=sorted(oo.glob('y*.json'));seen=0;qcache=oo/'pool';known=oo/'relaxed';YES=set(json.loads(known.read_text())if known.exists()else[]);total=len(L)
 def sep(y):
  assert y.max()*142<1e9 and y.min()>=0;K.price(P(A),len(A),P(y),P(best),P(ix));pool.update(map(int,ix[best>=0]));return int(d@y)-best[L].astype(np.int64).sum(axis=1)
 def ori(Y):
  R=A[Y];x=np.unpackbits(R['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];sc=(R['flag'][:,None]>>np.arange(15))&1;return np.c_[x,sc]
 cache=dr/f'{ty}-{template}-assignprice.npz';unchosen=np.arange(len(L),dtype=np.int32);paid=0
 if cache.exists():
  Z=np.load(cache);iv=np.zeros(65536,dtype=np.int32);iv[Z['r']]=np.arange(len(Z['r']));li=iv[L];oldw=Z['w'];mt=Z['m'];rt=Z['t'];assert len(oldw)<=len(ys)
  for j in range(len(oldw)):
   y=np.array(json.loads(ys[j].read_text()),dtype='i');assert np.array_equal(y,oldw[j]);unchosen=unchosen[rt[j]<=mt[j,li[unchosen]].sum(axis=1)]
  paid=len(oldw);found=set(range(len(L)))-set(unchosen)
 for f in ys[paid:]:found|=set(np.flatnonzero(sep(np.array(json.loads(f.read_text()),dtype='i'))>0))
 if qcache.exists():pool.update(json.loads(qcache.read_text()))
 if template!='T14' and not ys:
  for g in [ty]:
   for fd in sorted((dr/f'{g}-T14-prices').glob('y*.json')):
    y=np.array(json.loads(fd.read_text()),dtype='i');gg=sep(y);add=set(map(int,np.flatnonzero(gg>0)))-found
    if add:
     f2=oo/f'y{len(ys):05d}.json';f2.write_text(fd.read_text());ys.append(f2);found|=add
 sep(np.ones(len(d),dtype='i'));base=len(found);print('catalog',ty,len(A),'tested',len(ys),'already strict',len(found),'of',total,'old relaxed',len(YES),flush=True)
 start=time.monotonic()
 for t in range(offset,min(end,total)):
  if t in found or t in YES:continue
  F,qt=np.unique(L[t],return_counts=True);look={h:i for i,h in enumerate(F)}
  for it in range(225):
   ids=np.array(sorted(pool),dtype=int);ids=ids[np.isin(A['base'][ids],F)];G=np.array([look[h]for h in A['base'][ids]],dtype=int)
   if len(set(G))<len(qt):
    print('impossible missing role',t,flush=True);found.add(t);break
   X=ori(ids);n=len(ids);E0=np.c_[(G[:,None]==np.arange(len(qt))).T,np.zeros(len(qt))];A0=np.c_[-X.T,-np.ones(len(d))];ss=linprog(np.r_[np.zeros(n),1.],A_ub=csc_matrix(A0),b_ub=-d,A_eq=csc_matrix(E0),b_eq=qt,bounds=(0,None),method='highs',options={'presolve':True})
   if not ss.success:print('failure',t,ss.status,flush=True);break
   if ss.fun<1.e-8:YES.add(t);break
   y=np.rint(-ss.ineqlin.marginals*2e6).clip(0,None).astype('i');gap=sep(y);new=set(map(int,np.flatnonzero(gap>0)))-found
   if new:
    fd=oo/f'y{len(ys):05d}.json';fd.write_text(json.dumps(y.tolist(),separators=(',',':')));ys.append(fd);found|=new
    print('price',t,it,'cert',len(found),'new',len(new),'left',total-len(found),'min gap',gap[list(new)].min(),'time',round(time.monotonic()-start,1),flush=True)
   if t in found:break
  seen+=1
  if seen%8==0:known.write_text(json.dumps(sorted(map(int,YES))));qcache.write_text(json.dumps(sorted(map(int,pool))))
 known.write_text(json.dumps(sorted(map(int,YES))));qcache.write_text(json.dumps(sorted(map(int,pool))));print('summary',ty,template,'certified',len(found),'relaxyes',len(YES),'of',total,flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],sys.argv[3]if len(sys.argv)>3 else'T14',int(sys.argv[4])if len(sys.argv)>4 else 100000,int(sys.argv[5])if len(sys.argv)>5 else 0)
