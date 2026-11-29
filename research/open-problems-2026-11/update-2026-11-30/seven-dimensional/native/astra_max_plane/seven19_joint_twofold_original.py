"""Seven-dimensional joint capacity relaxation. An actual remaining row which supplies ANY of the designated two-step genuine cut requirements belongs to a finite chart-free arrangement catalogue. Such a row is charged for its same true 127-point incidence, first/second-fold credits and competing single-fold edge budgets. Other rows get independently optimistically chosen hits in each of four layers, no positive quota credit, and are allowed to consume no limiting cut capacity. Floating warm simplex only proposes nonnegative integer price certificates, which this runner checks directly."""
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import numpy as np,sys,json
from scipy.optimize._highspy._core import _Highs,HighsModelStatus,kHighsInf
from scipy.sparse import csr_matrix
from seven19_twofold_sources import chart,CUBE,CUT,cut,E
from seven19_double_fold import merged
from seven19_layers import signatures
@lru_cache(None)
def shapes():
 a=np.array(list(signatures()),dtype='i4');return np.array([z for z in a if not np.any(np.all(a>=z,axis=1)&np.any(a>z,axis=1))],dtype='i4')
groups=[np.array([s-1 for s in range(1,128)if min(s.bit_count(),8-s.bit_count())==i],dtype='i4')for i in range(1,5)]
def non(y,new=False):
 order=[g[np.argsort(-y[g],kind='stable')]for g in groups];pref=[np.r_[0,np.cumsum(y[g],dtype='i8')]for g in order];C=shapes();v=np.sum([pref[j][C[:,j]]for j in range(4)],axis=0)
 if not new:return int(max(v))
 want=[] 
 for c in C:
  t=np.zeros(len(y),'i4')
  for g,k in zip(order,c):t[g[:k]]=1
  want.append(t)
 return np.array(want),v
def physical(g,extra,export=False,pool=None):
 gs=[v for i,v in enumerate(E)if g>>i&1];cuts=[cut(*e)for e in gs];B=cuts+list(extra);free=19-len(B);S0=[];P2={};forbid=set();up=[]
 for e,c in zip(gs,cuts):
  diag=CUBE^c;rep=[j for j in range(8)if j not in e]+[e[0]];ed=list(combinations(range(7),2));masks=[diag&cut(rep[a],rep[b])for a,b in ed];R=[b&diag for b in B];ef=[R.count(v)for v in masks];assert max(ef)<=1;S0.append((diag,set(masks),7-sum(ef)));forbid.add(diag)
  for t in combinations(range(7),3):
   T=[ed.index(x)for x in combinations(t,2)];n=sum(ef[j]for j in T)
   assert n<=2
   if n>=1:
    if n==2:
     for j in T:
      if not ef[j]:forbid.add(diag^masks[j])
    elif n==1:up.append(([diag^masks[j]for j in T if not ef[j]],1))
  for j,z in enumerate(masks):
   if ef[j]:
    forbid.add(diag^z);a,b=ed[j];f=tuple(sorted((rep[a],rep[b])));m,di,cs=chart(e,f);P2[di]=(m,cs)
   else:up.append(([diag^z],1))
 S2=[];cand=set();
 for diag,(m,cs)in P2.items():
  R=[b&diag for b in B];assert R.count(0)==2;quota=7-sum(x in cs for x in R);S2.append((diag,cs,quota));forbid.add(diag);cand.update(m)
  for h in cs:
   n=R.count(h);assert n<=2
   if n==2:forbid.add(diag^h)
 # Nonresponding originals cannot gain a positive onefold credit: a newly obtained cut is distinct from every inherited cut (or would repeat); after merging any such inherited edge it remains a cut.
 if pool is not None:cand.update(pool)
 cand=sorted(h for h in cand if h not in CUT and all(h&v for v in forbid));U=len(up);ub=np.array([-v for _,v in up],'i4');D=np.r_[[max(0,7-sum(h>>s&1 for h in B))for s in range(1,128)],[max(0,t)for _,_,t in S0+S2],ub].astype('i4')
 if export:return cand,forbid,D,free
 X=np.array([[(h>>s)&1 for s in range(1,128)]+[int((h&di)in vals)for di,vals,_ in S0+S2]+[-int(any(not(h&v)for v in forbidden))for forbidden,n in up]for h in cand],dtype='i4');return X,D,free,len(S2)
class Sep:
 def __init__(self,X,D,L):
  dim=len(D);self.dim=dim;h=self.h=_Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('presolve','off');h.setOptionValue('solver','simplex');h.setOptionValue('simplex_strategy',1)
  h.addVars(dim+1,np.zeros(dim+1),np.full(dim+1,kHighsInf));h.addRow(1,1,dim,np.arange(dim,dtype='i4'),np.ones(dim));h.changeColsCost(dim+1,np.arange(dim+1,dtype='i4'),np.r_[-D,L].astype(float));self.rows(X);self.seen=set()
 def rows(self,Q):
  if len(Q)==0:return
  m=csr_matrix(np.c_[Q,-np.ones(len(Q))].astype(float));self.h.addRows(len(Q),np.full(len(Q),-kHighsInf),np.zeros(len(Q)),m.nnz,m.indptr,m.indices,m.data)
 def run(self,X,D,L):
  for j in range(600):
   self.h.run();assert self.h.getModelStatus()==HighsModelStatus.kOptimal
   if self.h.getObjectiveValue()>=-1e-7:return None,j
   val=np.array(self.h.getSolution().col_value);y=np.maximum(0,np.rint(val[:-1]*2000000)).astype('i4');z,zv=non(y,True);cap=max(int(np.max(X@y))if len(X)else 0,int(max(zv)));gap=int(D@y)-L*cap
   if gap>0:return (y.tolist(),cap,gap),j
   new=[]
   for row,wt in zip(z,zv):
    key=row.tobytes()
    if wt>=val[-1]*2000000-200 and key not in self.seen:self.seen.add(key);new.append(row)
   if not new:return None,j
   self.rows(np.array(new))
  return None,600
def go(root,K,ledger,scope):
 root=Path(root);K=int(K);out=Path(ledger);out.mkdir(exist_ok=True,parents=True);scope=int(scope)
 if K==0:
  inputs=[(int(q.split()[0]),None)for q in(root/'atlas83.tsv').read_text().splitlines()if int(q.split()[1])>=6 and (not scope or int(q.split()[1])==scope)]
 else:inputs=[(int(d.name.split('-')[0]),d)for d in sorted(root.glob(f'*-{K}'))if(d/'x.keep').exists()]
 for g,d in inputs:
  if d is None:jobs=[(-1,[])]
  else:
   lines=(d/'input').read_text().splitlines();n=int(lines[0].split()[2]);H=[int(z[0])+(int(z[1])<<64)for l in lines[2:2+n]for z in[l.split()]];ids=np.fromfile(d/'x.keep','<i4');key=np.fromfile(d/'x.key','<i4').reshape(-1,K);jobs=[(int(i),[H[j]for j in key[i]])for i in ids]
  for i,extra in jobs:
   f=out/f'{g}-{i}.json'
   if f.exists():continue
   X,D,L,n=physical(g,extra);v,t=Sep(X,D,L).run(X,D,L);f.write_text(json.dumps(dict(graph=g,index=i,columns=len(X),features=len(D),partitions=n,steps=t,proof=v),separators=(',',':')));print(g,i,len(X),len(D),n,t,('gap '+str(v[-1])if v else'OPEN'),flush=True)
if __name__=='__main__':go(*sys.argv[1:])
