"""Exact resource constraints for 6D genuine cut images on each initial true-cut contraction: every new edge at most one, every two that close a triangle against a fixed old edge at most one, and any three forming a triangle at most two. Only ~100 of 7.8 million native orientations trigger such a 6D cut, which permits sparse exact pricing without a large extra file."""
from pathlib import Path
from itertools import combinations
import numpy as np,ctypes,json,sys,time,os
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from seven19_graph_transfer import transfer
dt=np.dtype([('mask','<u8',2),('base','<u2'),('flag','<u2')])
def data(ty,root):
 h=Path(root);A=np.memmap(h/f'{ty}16.bin',dtype=dt,mode='r');I=np.where((A['flag']&31)>0)[0];S=A[I];G=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];e7=list(combinations(range(7),2));bk=[int(x[0])+(int(x[1])<<64)for x in S['mask']];events=[];UB=[];labels=[];idx={int(i):u for u,i in enumerate(I)}
 for k,e in enumerate(G):
  a,b=e;labels0=[(j,)for j in range(8)if j not in e]+[e];loc={v:i for i,g in enumerate(labels0)for v in g};Told={tuple(sorted((loc[c],loc[d])))for c,d in G if(c,d)!=e};Q=sorted(j for j,ed in enumerate(e7)if ed not in Told);cutm=[];diag=sum(1<<m for m in range(1,128)if (m>>a^m>>b)&1==0)
  for c,d in e7:
   u,v=labels0[c][0],labels0[d][0];cutm.append(diag&sum(1<<m for m in range(1,128)if (m>>u^m>>v)&1))
  hit=np.array([cutm.index(bm&diag)if (S['flag'][j]>>k)&1 else-1 for j,bm in enumerate(bk)]);used=sorted(set(hit.tolist())-{-1});assert all(j in Q for j in used)
  for t in (1,2,3):
   for ss in combinations(used,t):
    edges={e7[j]for j in ss};new=Told|edges
    tri=any(all(tuple(sorted(x))in new for x in combinations(w,2))for w in combinations(range(7),3))
    if t>1 and not tri:continue
    if t==3 and any(any(all(tuple(sorted(x))in(Told|{e7[i]for i in uu})for x in combinations(w,2))for w in combinations(range(7),3))for uu in combinations(ss,2)):continue
    events.append(np.isin(hit,ss).astype(np.int8));UB.append(1 if t<=2 else 2);labels.append((k,ss))
 return A,I,np.array(events,dtype=np.int8),np.array(UB,dtype=int),labels
def run(ty,root,tag='T13',manual=None):
 h=Path(root);A,I,E,UB,labels=data(ty,h);L=np.load(h/f'{tag}.npy');N=len(A);la=Path(__file__).resolve().parent;out=h/f'{ty}-{tag}-ec';out.mkdir(exist_ok=True);B=h/f'{ty}-{tag}-prices';qt=json.loads((B/'relaxed').read_text())if manual is None else json.loads(Path(manual).read_text());aids=set(map(int,I));INV={v:i for i,v in enumerate(I.tolist())};pool=set(json.loads((B/'pool').read_text()))|aids;K=ctypes.CDLL(str(h/'price16s.so'));P=lambda a:a.ctypes.data_as(ctypes.c_void_p);K.price.argtypes=[ctypes.c_void_p,ctypes.c_int,*([ctypes.c_void_p]*4)];best=np.empty(65536,dtype='i');ix=best.copy();pen=np.zeros(N,dtype=np.int32);S=np.arange(1,128,dtype=np.int32);G=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];D=np.r_[7-sum((S>>u^S>>v)&1 for u,v in G),[3]*5,[4]*10,-UB];done=set();ys=sorted(out.glob('y*.json'));tot=len(L)
 def sep(y):
  pen[I]=y[142:]@E;K.price(P(A),N,P(y),P(best),P(ix),P(pen));pool.update(map(int,ix[best>-10**8]));return D@y-best[L].astype(np.int64).sum(axis=1)
 for f in ys:done|=set(np.where(sep(np.array(json.loads(f.read_text()),dtype='i'))>0)[0])
 for t in qt:
  if t in done:continue
  F,m=np.unique(L[t],return_counts=True);look={f:j for j,f in enumerate(F)}
  for it in range(65):
   ids=np.array(sorted(pool),dtype=int);ids=ids[np.isin(A['base'][ids],F)];G0=np.array([look[f]for f in A['base'][ids]]);n=len(ids);R=A[ids];M=np.unpackbits(R['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];flags=(R['flag'][:,None]>>np.arange(15))&1;C=np.zeros((len(ids),len(UB)),dtype='i1')
   for j,v in enumerate(ids):
    if int(v)in aids:C[j]=-E[:,INV[int(v)]]
   X=np.c_[M,flags,C];eq=np.c_[(G0[:,None]==np.arange(len(F))).T,np.zeros(len(F))];aa=np.c_[-X.T,-np.ones(len(D))];ss=linprog(np.r_[np.zeros(n),1.],A_ub=csc_matrix(aa),b_ub=-D,A_eq=csc_matrix(eq),b_eq=m,bounds=(0,None),method='highs',options={'presolve':True});assert ss.success
   if ss.fun<1e-7:print('still relaxed',t,it,flush=True);break
   y=np.rint(-ss.ineqlin.marginals*2e6).clip(0,None).astype('i');gg=sep(y);add=set(np.flatnonzero(gg>0))-done
   if add:
    q=out/f'y{len(ys):05d}.json';q.write_text(json.dumps(y.tolist(),separators=(',',':')));ys.append(q);done|=add;print('new native conflict',t,it,'captures',len(set(qt)&done),'of current',len(qt),'templates',len(done),'of',tot,flush=True)
   if t in done:break
 print('gap',len(qt),'->',len(set(qt)-done),'complete source scope',len(done),flush=True)
if __name__=='__main__':run(*sys.argv[1:])
