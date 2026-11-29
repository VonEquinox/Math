"""Full-family actual-cut capacities under folds, computed by literal intersection counts, compressed by addition over graph-stabilizer orbits. An integer upwards round of per-column scores can only weaken necessity."""
from seven19_partition_constraints import allfold
from itertools import combinations
import os
import numpy as np
class FoldFeatures:
 def __init__(self,G,aut):
  E=list(combinations(range(8),2));gg=sum(1<<E.index(e)for e in G);ts={k:(h>>1,b)for h,k,_,b in allfold()if b>=3};rem=set(ts);masks=[];ends=[];rhs=[];cs=[];sz=[];df=[];div=[]
  maps=[[1<<E.index(tuple(sorted((p[i],p[j])))) for i,j in E]for p in aut]
  Pair={}
  if os.environ.get('SEVEN_EXACT_PAIR_CUT'):
   from seven19_pair_template_graphs import get
   Pair=get(gg)
  D={3:(1,21,11),4:(3,50,13),5:(3,55,15),6:(3,57,17),7:(7,133,18)}
  while rem:
   x=min(rem);I=[i for i in range(28)if x>>i&1];z=sorted({sum(p[i] for i in I)for p in maps});rem.difference_update(z);b=ts[x][1];f=(x&gg).bit_count();a,k,L=D[b];rr=k-a*(19-f)-(len(G)-f);rz=L-(19-f);scale=max(1,(a*len(z)+115)//116)
   if b==6 and f==2 and os.environ.get('SEVEN_NO_SIXCUT_LIFT'):
    rr+=1 # Exactly 17 sheets left, all real; 6 actual cuts cannot lift back to 18/7 in 6D.
   elif b==6 and f==2 and os.environ.get('SEVEN_EXACT_PAIR_CUT'):
    from seven19_pair_template_graphs import get
    dirs=tuple(e for e in G if x>>E.index(e)&1);assert len(dirs)==2
    if not Pair[dirs][-1]:rr+=1
   # Upper-round every individual score before adding; no equality assumptions on separate sheets.
   key=lambda t:(t+scale-1)//scale
   rhs +=[key(len(z)*rr),key(len(z)*rz)];div.append(scale);sz.append(len(z));cs.append(a);ends.append(len(masks));df.append(1<<(b-2));masks.extend([ts[j][0]for j in z]);
  self.mask=np.array([(h%(1<<64),h>>64) for h in masks],dtype=np.uint64);self.ends=np.array(ends);self.multi=np.array(cs);self.rhs=np.array(rhs,dtype=np.int32);self.df=np.repeat(df,sz).astype(np.int8);self.div=np.array(div)
 def features(self,inc):
  b=np.packbits(np.c_[inc,np.zeros(len(inc),dtype='int8')],axis=1,bitorder='little').copy().view('<u8').ravel().reshape(-1,2);Z=[]
  for i in range(0,len(inc),20):
   H=np.bitwise_count(b[i:i+20,:1]&self.mask[:,0])+np.bitwise_count(b[i:i+20,1:]&self.mask[:,1]);neg=np.add.reduceat(H==0,self.ends,axis=1,dtype=np.int16);pos=np.add.reduceat(H==self.df,self.ends,axis=1,dtype=np.int16);v=pos-self.multi*neg;W=np.stack([-(np.floor_divide(-v,self.div)),-(np.floor_divide(neg,self.div))],axis=2).reshape(len(H),-1);assert W.min()>=-127 and W.max()<=127;Z.append(W)
  return np.vstack(Z)if Z else np.empty((0,len(self.rhs)),dtype=np.int16)
