from seven19_triple_loss_lift import *
import ctypes,json,subprocess,os
def go(ty,dr,only=True):
 dr=Path(dr);M=atlas(dr/f'{ty}.bin');L=np.array(templates());K=ctypes.CDLL(str(dr/'price.so'));best=np.empty(65536,dtype='i');ix=best.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];P=lambda a:a.ctypes.data_as(I);Q=json.loads((dr/f'{ty}-virtual/all.json').read_text());ys=np.array(Q['y'],dtype='i');Z=[];Z0=[];inte=[];C0=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype=np.int32);d=np.r_[7-sum(((s0>>i)^(s0>>j))&1 for i,j in C0),[3]*5]
 for y,row in zip(ys,Q['m']):
  K.price(P(M),len(M),P(y),P(best),P(ix));inte.append(int(best[0]));zg=d@y-best[L].astype('int64').sum(axis=1);Z0.append(zg);Z.append(zg+best[0]-row[0])
 Z=np.array(Z);Z0=np.array(Z0);todo=np.flatnonzero(Z.max(axis=0)<=0);ids=np.where(np.any(Z0[:,todo]>0,axis=1))[0].tolist();print('unseparated',len(todo),'per-fiber prices',len(ids),flush=True)
 fn=dr/f'{ty}-fiber';fn.write_text(str(len(ids))+'\n'+'\n'.join(str(inte[i])+' '+' '.join(map(str,ys[i]))for i in ids)+'\n');subprocess.run([dr/'rankfiber',dr/f'{ty}.in',fn,fn.with_suffix('.max')],check=True);RR=np.loadtxt(fn.with_suffix('.max'),dtype=int).reshape(-1,127);X=np.broadcast_to(Z[:,:,None],(*Z.shape,127)).copy()
 for i,r in zip(ids,RR):X[i]=Z0[i,:,None]+inte[i]-r[None,:]
 Xmax=X.max(axis=0);print('per-fiber all',int(np.all(Xmax>0,axis=1).sum()),'remaining tmpl / parity',[(int(t),(np.where(Xmax[t]<=0)[0]+1).tolist())for t in range(180)if Xmax[t].min()<=0],flush=True)
 o=dr/f'{ty}-rankfiber-res.json';o.write_text(json.dumps(dict(ids=ids,m=RR.tolist(),inte=inte),separators=(',',':')))
 cert=Path(__file__).resolve().parent/f'certificate_examples/seven19_triple_loss_{ty}_rank.json'
 if np.min(Xmax)<=0:return
 T=(X>0).reshape(len(ys),-1);left=np.ones(T.shape[1],dtype=bool);sel=[]
 while left.any():
  besti=int(np.argmax(T@left.astype(int)));assert np.any(T[besti]&left);sel.append(besti);left&=~T[besti]
 Y=ys[sel];cert.write_text(json.dumps([[[j,int(y[j])]for j in range(132)if y[j]]for y in Y],separators=(',',':')));print('final true fiber prices',len(sel),'minimal strict margin',int(X[sel].max(axis=0).min()),flush=True)
if __name__=='__main__':go(*sys.argv[1:])
