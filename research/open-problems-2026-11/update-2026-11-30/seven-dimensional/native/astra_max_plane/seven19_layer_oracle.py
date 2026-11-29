"""A memory-free universal upper oracle for one additional original seven-dimensional row: choose any of the exact 1490 aggregate Cramer/wedge physical four-layer cardinality vectors, then select its points independently per augmented layer. All ten positive double-fold cut flags are granted. The resulting upper bound needs no multi-million-row on-disk matrix, applies across ALL cut graphs, and overestimation is harmless."""
from pathlib import Path
import numpy as np
class Layer:
 def __init__(self,path):
  ls=Path(path).read_text().splitlines();n,nf,*rest=map(int,ls[0].split());rows=[tuple(map(int,l.split()))for l in ls[nf+1:]];assert len(rows)==n==1490;v=np.arange(1,128,dtype='i4');X=np.array([[s>>i&1 for i in range(7)]for s in v],dtype='i4');w=np.array([min(int(s).bit_count(),8-int(s).bit_count())for s in v]);self.groups=[np.flatnonzero(w==i)for i in range(1,5)];a=np.array(rows,dtype='i4');M=X@a[:,2:9].T==a[:,1];ct=np.unique(np.array([M[s].sum(axis=0)for s in self.groups]).T,axis=0);self.ct=np.array([c for j,c in enumerate(ct)if not np.any(np.all(ct>=c,axis=1)&np.any(ct>c,axis=1))],dtype='i4');self.X=[];self.dic={};rr=np.random.default_rng(17239)
  for i in range(30):self.call(rr.integers(0,200,137,dtype='i4'))
  self.nn=len(self.X)
 def call(self,y):
  inds=[g[np.argsort(-y[g],kind='stable')] for g in self.groups];pref=[np.r_[0,np.cumsum(y[g],dtype='i8')]for g in inds];val=sum(p[self.ct[:,i]]for i,p in enumerate(pref))+int(sum(y[127:]));idx=[]
  for c in self.ct:
   a=np.zeros(137,np.uint8);a[127:]=1
   for i,l in enumerate(c):a[inds[i][:l]]=1
   key=a.tobytes();j=self.dic.get(key)
   if j is None:j=len(self.X);self.dic[key]=j;self.X.append(a)
   idx.append(j)
  self.ids=np.array(idx,dtype='i4');self.val=np.array(val,dtype='i4');return int(max(val))
 def get(self,idx):return np.array([self.X[j]for j in idx],dtype=float)
