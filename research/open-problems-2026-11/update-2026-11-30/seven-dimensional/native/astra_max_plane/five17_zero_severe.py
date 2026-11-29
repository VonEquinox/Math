"""Five-dimensional 17-sheet seven-cover with six true cuts and all eleven remaining sheets extendible to dense: exact Schur-complement mod-3 even-excess inversion and signed quartic slot count."""
from itertools import combinations,combinations_with_replacement as mr
from collections import Counter
import numpy as np
from five7_cut_frontier import gen
from pathlib import Path
import json
E=list(combinations(range(6),2));tr=[s for s in range(1,32)if s.bit_count()%2];X=np.array([[(s>>i^s>>j)&1 for i,j in E]for s in range(1,32)],dtype=int);pm=[min((1<<i)|(1<<j),63^((1<<i)|(1<<j)))for i,j in E];B=X[np.array(pm)-1].T;G=np.c_[B,np.eye(15,dtype=int)]%3
for j in range(15):
 i=next(i for i in range(j,15)if G[i,j]);G[[i,j]]=G[[j,i]];G[j]=G[j]*G[j,j]%3;y=G[:,j].copy();y[j]=0;G=(G-y[:,None]*G[j])%3
inv=G[:,15:];assert np.array_equal(inv@B%3,np.eye(15))
def gen():
 c=Counter();P=[]
 for aa in mr(tr,2):
  z=X[np.array(aa)-1].sum(0);x0=inv@z%3;left=9-int(x0.sum())
  if left<0 or left%3:continue
  for xx in mr(range(15),left//3):
   x=x0+3*np.bincount(list(xx),minlength=15);d=B@x-z
   if any(d%6):continue
   c['mod6']+=1;v=-d//6;
   if sum(abs(v))>11 or (sum(v)-11)%2:continue
   c['fits']+=1;P.append((aa,x.tolist(),v.tolist()))
 return c,P
if __name__=='__main__':
 c,P=gen();print(c,'first',P[:1]);Path('/tmp/five170.json').write_text(json.dumps(P,separators=(',',':')))
