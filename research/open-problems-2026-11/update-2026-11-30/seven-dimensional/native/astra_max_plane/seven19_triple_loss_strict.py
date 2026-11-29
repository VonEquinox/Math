from seven19_triple_loss_lift import *
import ctypes,json,subprocess,os
def go(ty,dr):
 dr=Path(dr);Q=np.array(templates());M=atlas(dr/f'{ty}.bin');K=ctypes.CDLL(str(dr/'price.so'));best=np.empty(65536,dtype='i');ix=best.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];P=lambda a:a.ctypes.data_as(I)
 Y=[np.array(json.load(open(s)),dtype='i')for s in sorted((dr/f'{ty}.priced').glob('*.json'))];assert Y
 F0=(dr/f'{ty}-y');F0.write_text(str(len(Y))+'\n'+'\n'.join(' '.join(str(i)for i in w)for w in Y)+'\n');subprocess.run([dr/'anyhole',dr/f'{ty}.in',F0,F0.with_suffix('.max')],check=True)
 native=[];whole=[];C0=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype=np.int32);d=np.r_[7-sum(((s0>>i)^(s0>>j))&1 for i,j in C0),[3]*5]
 for y,l in zip(Y,F0.with_suffix('.max').read_text().splitlines()):
  K.price(P(M),len(M),P(y),P(best),P(ix));assert np.all(best[Q]>=0);native.append(d@y-best[Q].astype('int64').sum(axis=1));z=int(l.split()[0]);assert z>=best[0];best[0]=z;whole.append(d@y-best[Q].astype('int64').sum(axis=1))
 for name,Z in [('normalized',native),('all actual',whole)]:
  m=np.max(Z,axis=0);print(ty,name,'prices',len(Y),'certified',int((m>0).sum()),'minimum margin',m.min(),'open',np.where(m<=0)[0].tolist(),flush=True)
 return whole
if __name__=='__main__':go(*sys.argv[1:])
