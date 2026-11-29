"""Apply the exact (raw) five-dimensional c=6 template after *every* two-edge contraction in dimension seven. Rows hold also at c>6; no cover is assumed invariant."""
from itertools import combinations
import numpy as np
from seven19_pair_template_graphs import get,F
class ExactSix:
 def __init__(self,g,aut):
  MM=get(g);free=set(MM);rec=[];rhs=[]
  while free:
   e=min(free);o=sorted({tuple(sorted(tuple(sorted((p[x],p[y])))for x,y in e))for p in aut});free-=set(o);R=[]
   for k in o:
    blk,fx,avail=MM[k];n=fx.bit_count();S=np.array([[j in b for b in blk]for j in range(8)],dtype=np.int16);old=np.array([[int(bool(fx>>j&1)and i in pair)for j,pair in enumerate(F)]for i in range(6)]).sum(axis=1);R.append((S,old))
   h=len(o);rec.append(R);rhs.extend([h*(7-n),h*(70-10*n),h*(60-10*n),sum(4*(6-n)-42+int(sum(z))for _,z in R)])
  self.rec=rec;self.rhs=rhs
 def apply(self,V):
  n=len(V);out=[]
  for O in self.rec:
   ss=np.zeros((n,4),dtype=np.int16)
   for S,z in O:
    a=V[:,1:]@S;d=V[:,:1];k=np.count_nonzero(a,axis=1);h=(a==d).sum(axis=1);cut=((k==2)&(h==2)).astype(np.int16);E=np.all(3*a==d,axis=1);A=(k==4)&(h==3)&((a==-d).sum(axis=1)==1);bad=1-cut-E.astype(np.int16)-A.astype(np.int16);ss[:,0]+=cut+E;ss[:,1]+=10*cut+A;ss[:,2]+=10*cut-bad;ss[:,3]+=4*cut-h
   out.append(ss)
  return np.concatenate(out,axis=1)if out else np.empty((n,0),dtype=np.int16)
