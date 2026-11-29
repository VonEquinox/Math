"""Incremental LP discovery only. No solver-dependent conclusion is a proof: all proposed inequalities undergo a separate INTEGER all-directions evaluation."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.optimize._highspy._core import _Highs,kHighsInf,HighsModelStatus
class Warm:
 def __init__(self,n):
  self.n=n;h=self.h=_Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('presolve','off');h.setOptionValue('solver','simplex')
  h.addVars(n,np.zeros(n),np.full(n,kHighsInf));h.addRow(1.,1.,137,np.arange(137,dtype='i4'),np.ones(137))
 def change(self,c):
  assert len(c)==self.n;self.h.changeColsCost(self.n,np.arange(self.n,dtype='i4'),np.ascontiguousarray(c,dtype=np.float64))
 def rows(self,X,e=0):
  if not len(X):return
  a=np.zeros((len(X),self.n));a[:,:137]=X;a[:,137+e]=-1;A=csr_matrix(a);self.h.addRows(len(X),np.full(len(X),-kHighsInf),np.zeros(len(X)),A.nnz,A.indptr,A.indices,A.data)
 def solve(self):
  self.h.run();assert self.h.getModelStatus()==HighsModelStatus.kOptimal;return self.h.getObjectiveValue(),np.asarray(self.h.getSolution().col_value)
class Primal:
 def __init__(self,nrole):
  self.n=137+nrole;self.m=nrole;h=self.h=_Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('presolve','off');h.setOptionValue('solver','simplex');h.setOptionValue('simplex_strategy',1);h.addRows(self.n,np.zeros(self.n),np.r_[np.full(137,kHighsInf),np.zeros(nrole)],0,np.empty(self.n+1,'i4')*0,np.empty(0,'i4'),np.empty(0));h.addCol(1,0,kHighsInf,137,np.arange(137,dtype='i4'),np.ones(137))
 def change(self,req,roles):
  lb=np.r_[req,roles].astype(float);ub=np.r_[np.full(137,kHighsInf),roles].astype(float);[self.h.changeRowBounds(j,float(a),float(b)) for j,(a,b) in enumerate(zip(lb,ub))]
 def cols(self,X,r=0):
  if not len(X):return
  a=np.zeros((len(X),self.n));a[:,:137]=X;a[:,137+r]=1;C=csr_matrix(a);self.h.addCols(len(X),np.zeros(len(X)),np.zeros(len(X)),np.full(len(X),kHighsInf),C.nnz,C.indptr,C.indices,C.data)
 def solve(self):
  self.h.run();assert self.h.getModelStatus()==HighsModelStatus.kOptimal;d=np.array(self.h.getSolution().row_dual);return self.h.getObjectiveValue(),np.r_[d[:137],-d[137:]]
