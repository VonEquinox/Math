from native_graph_k5_cal2_fastweights import *
from scipy.sparse import csc_matrix,csr_matrix,bmat
from scipy.optimize import linprog
import numpy as np
z=t/'cal2';targets=json.load((z/'leftNativeFinalModels.json').open());out2=z/'leftLast';out2.mkdir(exist_ok=True);sh,mo=map(int,sys.argv[1:]);
for who,(aa,bb,graph,lim)in enumerate(targets):
 if who%mo!=sh:continue
 groups=[];stats=[];Rsets=[]
 for ar,bc,ar0,bc0 in lim:
  pool=set();cs={bc};ii=[i for i in range(24)if ar>>i&1]
  for i in ii:cs.update({q&SS[i]for q in cs})
  for q in cs:
   if not q or bc0&~q:continue
   a=sum(1<<i for i in ii if not q&~SS[i]);
   if a and not ar0&~a:pool.add((a,q))
  assert pool;rm,cm=np.array(sorted(pool),dtype=np.int64).T;groups.append(csr_matrix((((rm[:,None]>>ix)&1)*(((cm[:,None]>>jx)&1)|rs0)).astype(np.int8)));stats.append(len(rm));Rsets.append((rm,cm))
 n=len(groups);off=np.cumsum([0]+stats);N=off[-1];q=np.repeat(np.arange(n),stats);T0=csr_matrix((np.ones(N),(q,np.arange(N))),shape=(n,N));r0=bmat([[*[-v.T for v in groups],None],[*[T0[:,off[h]:off[h+1]]for h in range(n)],csr_matrix(-np.ones((9,1)))]],format='csc');f=linprog(np.r_[np.zeros(N),1],A_ub=r0,b_ub=np.r_[-dem,np.zeros(n)],bounds=(0,None),method='highs');assert f.success;w=np.rint(-f.ineqlin.marginals[:len(E)]*10**6).astype(np.int64);caps=[int((u@w).max())for u in groups];total=int(dem@w);need=sum(caps);good=total>need;print('LEFT GRID',who,aa,bb,'strict'if good else'OPEN',total,need,'fractional',f.fun,flush=True)
 if good:
  win=[(int(o),d,(i,j))for(i,j,d),o in zip(E,w)if o];(out2/f'{who}.json').write_text(json.dumps({'i':who,'shores':[aa,bb],'graph':graph,'support':lim,'w':win,'counts':stats,'caps':caps,'demand':total},separators=(',',':')))
