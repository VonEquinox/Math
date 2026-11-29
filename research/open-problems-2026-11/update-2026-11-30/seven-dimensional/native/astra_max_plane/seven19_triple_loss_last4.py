"""Specific fixed singleton-parity subcase. No need to pay for a globally full-rank 7D vanisher when it is already certified separately. Optimistically allow ANY six-cube maximal clipped trace; other 13 noncuts retain their exact four-base roles."""
from seven19_triple_loss_lift import *
from seven19_triple_loss_singletonfiber import build
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
import ctypes,json
def run(dr):
 dr=Path(dr);ty='Y';R0=atlas(dr/f'{ty}.bin');R=np.array(R0[R0['base']!=0]);L=np.array(templates());l=L[:,1:];assert np.all(L[:,0]==0);K=ctypes.CDLL(str(dr/'price.so'));best=np.empty(65536,dtype='i');ix=best.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];P=lambda a:a.ctypes.data_as(I);h,b,g=build();h=np.unique(h&~b);x0=np.unpackbits(h.copy().view('u1').reshape(-1,8),axis=1,bitorder='little')[:,1:].copy();s0=np.arange(1,128,dtype='i');edges=[(0,1),(2,3),(4,5),(0,2),(2,4)];d=np.r_[7-sum((s0>>i^s0>>j)&1 for i,j in edges),[3]*5];n=len(R);v0=np.unpackbits(R['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];v=np.c_[v0,*[(R['trig']==j)for j in range(3)],R['off']&1,R['off']>>1];K0=R['base'];pool=set(np.where(R['trig']>=0)[0]);H=set();Y=[];done=set();Foc=[24,26,132,133]
 def sep(y):
  K.price(P(R),len(R),P(y),P(best),P(ix));mx=x0@y[:63];hp=int(np.argmax(mx));H.add(hp);pool.update(map(int,ix[best>=0]));best[0]=int(mx[hp]);return d@y-best[L].astype('int64').sum(axis=1)
 sep(np.ones(132,dtype='i'))
 for t in Foc:
  if t in done:continue
  F,qq=np.unique(L[t],return_counts=True);look={w:i for i,w in enumerate(F)}
  for it in range(150):
   ids=np.array(sorted(pool),dtype=int);ids=ids[np.isin(K0[ids],F)];hh=np.array(sorted(H));xx=np.r_[v[ids],np.pad(x0[hh],[(0,0),(0,69)])];G=np.array([look[s]for s in K0[ids]]+[look[0]]*len(hh));eq=np.c_[(G[:,None]==np.arange(len(F))).T,np.zeros(len(F))];au=np.c_[-xx.T,-np.ones(132)];o=linprog(np.r_[np.zeros(len(G)),1.],A_ub=csc_matrix(au),b_ub=-d,A_eq=csc_matrix(eq),b_eq=qq,bounds=(0,None),method='highs',options={'presolve':True});assert o.success
   if o.fun<1e-8:print('relaxed full sixcube clipped feasible',t,it,flush=True);break
   y=np.maximum(0,np.rint(-o.ineqlin.marginals*2e6)).astype('i');m=sep(y);hits=np.where(m>0)[0];new=set(Foc)&set(hits)-done
   if new:Y.append(y.tolist());done|=new;print('special trace sixcube certified',new,'incl margin',min(m[list(new)]),flush=True)
   if t in done:break
 print('completed',sorted(done),flush=True);pth=Path(__file__).resolve().parent/'certificate_examples/seven19_triple_loss_Y_slice.json';pth.write_text(json.dumps([[[i,v]for i,v in enumerate(z)if v]for z in Y],separators=(',',':')))
if __name__=='__main__':run(sys.argv[1])
