from seven19_triple_loss_lift import *
import ctypes,json,subprocess
def go(ty,dr):
 dr=Path(dr);M=atlas(dr/f'{ty}.bin');L=np.array(templates());K=ctypes.CDLL(str(dr/'price.so'));best=np.empty(65536,dtype='i');ix=best.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];P=lambda a:a.ctypes.data_as(I);Q=json.loads((dr/f'{ty}-virtual/all.json').read_text());ys=np.array(Q['y'],dtype='i');Z=[];Z0=[];inte=[];C0=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype=np.int32);d=np.r_[7-sum(((s0>>i)^(s0>>j))&1 for i,j in C0),[3]*5]
 for y,row in zip(ys,Q['m']):
  K.price(P(M),len(M),P(y),P(best),P(ix));inte.append(int(best[0]));zg=d@y-best[L].astype('int64').sum(axis=1);Z0.append(zg);Z.append(zg-best[0]*0+best[0]-row[0])
 Z=np.array(Z);Z0=np.array(Z0);todo=np.flatnonzero(Z.max(axis=0)<=0);indices=set();
 for j in todo:
  ids=np.flatnonzero(Z0[:,j]>0);score=Z0[ids,j]+0.5*Z[ids,j];indices.update(map(int,ids[np.argsort(-score)[:3]]))
 ids=sorted(indices);print('unseparated raw',len(todo),'rank-specific query',len(ids),flush=True)
 if not ids:return
 fn=dr/f'{ty}-rank';fn.write_text(str(len(ids))+'\n'+'\n'.join(str(inte[i])+' '+' '.join(map(str,ys[i]))for i in ids)+'\n');subprocess.run([dr/'rankhole',dr/f'{ty}.in',fn,fn.with_suffix('.max')],check=True);RR=[list(map(int,s.split()))for s in fn.with_suffix('.max').read_text().splitlines()];X=Z.copy()
 for j,r in zip(ids,RR):X[j]=Z0[j]+inte[j]-r[0]
 print('after exact rank full',int((X.max(axis=0)>0).sum()),'open',np.flatnonzero(X.max(axis=0)<=0).tolist(),flush=True)
 (dr/f'{ty}-rank-res.json').write_text(json.dumps(dict(ids=ids,m=RR,inte=inte),separators=(',',':')))
if __name__=='__main__':go(*sys.argv[1:])
