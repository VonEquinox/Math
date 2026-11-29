"""Select a small set cover among exact integer prices found by any method; the independent cold verifier recalculates all upper bounds without using search logs."""
from seven19_triple_loss_lift import *
import ctypes,json
def go(ty,dr):
 dr=Path(dr);M=atlas(dr/f'{ty}.bin');L=np.array(templates());K=ctypes.CDLL(str(dr/'price.so'));best=np.empty(65536,dtype='i');ix=best.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];P=lambda a:a.ctypes.data_as(I);Q=json.loads((dr/f'{ty}-virtual/all.json').read_text());ys=np.array(Q['y'],dtype='i');Z=[];C0=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype=np.int32);d=np.r_[7-sum(((s0>>i)^(s0>>j))&1 for i,j in C0),[3]*5]
 for y,row in zip(ys,Q['m']):
  K.price(P(M),len(M),P(y),P(best),P(ix));best[0]=row[0];Z.append(d@y-best[L].astype('int64').sum(axis=1))
 Z=np.array(Z);ok=Z>0;t=np.ones(180,dtype=bool);sel=[]
 while np.any(t):
  i=np.argmax(ok@t.astype(int));assert np.any(ok[i]&t),(ty,int(t.sum()));sel.append(int(i));t&=~ok[i]
 Y=ys[sel];p=Path(__file__).resolve().parent/f'certificate_examples/seven19_triple_loss_{ty}.json';p.write_text(json.dumps([[[j,int(y[j])]for j in range(132)if y[j]]for y in Y],separators=(',',':')));print('set cover',ty,len(ys),'->',len(Y),'margin',np.min(Z[sel].max(axis=0)))
if __name__=='__main__':go(*sys.argv[1:])
