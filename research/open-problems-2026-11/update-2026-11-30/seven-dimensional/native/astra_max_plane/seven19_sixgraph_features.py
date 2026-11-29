"""Optional stronger five-cut graph features: in each true 6D projection its maximal cut graph is simple triangle-free with >=7 edges and hence degrees <=5. A residual trace extendible to any prohibited edge consumes a real shared slot. Aggregate across the full graph action. Original seven-dimensional coefficients may be arbitrary."""
from itertools import combinations
import numpy as np
class SixFeatures:
 def __init__(self,E,aut):
  indices={};records=[];bounds=[];X=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)],dtype=int)
  def rep(a):return (a&-a).bit_length()-1
  for e0,e in enumerate(E):
   i,j=e;key=lambda l:(1<<i)|(1<<j) if l in e else 1<<l;cls=sorted(set(key(v)for v in range(8)));F=list(combinations(cls,2));fixed={tuple(sorted((key(a),key(b))))for a,b in E if (a,b)!=e};eq=X[:,i]==X[:,j];unc=[]
   for a,b in F:
    u=eq&(X[:,rep(a)]==X[:,rep(b)]);m=sum(1<<(v-1)for v,b in enumerate(u,1)if b);unc.append((m%2**64,m>>64))
   rows=[]
   for kind,sets in [('degree',[(s,)for s in cls]),('edge',F),('triangle',list(combinations(cls,3)))]:
    for ss in sets:
     L=[l for l,p in enumerate(F)if (ss[0]in p if kind=='degree' else set(p)<=set(ss))];ub={'degree':5,'edge':1,'triangle':2}[kind]-sum(F[l]in fixed for l in L);assert ub>=0
     def act(p):
      def pm(v):return sum(1<<p[i] for i in range(8)if v>>i&1)
      return (tuple(sorted((p[e[0]],p[e[1]]))),kind,tuple(sorted(pm(s) for s in ss)))
     ky=min(act(p)for p in aut)
     if ky not in indices:indices[ky]=len(bounds);bounds.append(0)
     jx=indices[ky];bounds[jx]+=ub;rows.append((jx,L))
   records.append((np.array(unc,dtype=np.uint64),rows))
  self.records=records;self.rhs=-np.array(bounds,dtype=np.int16)
 def features(self,inc):
  n=len(inc);m=np.packbits(np.c_[inc,np.zeros(n,dtype=np.int8)],axis=1,bitorder='little').copy().view('<u8');out=np.zeros((n,len(self.rhs)),dtype=np.int16)
  for un,parts in self.records:
   hit=((m[:,0:1]&un[:,0])==0)&((m[:,1:2]&un[:,1])==0)
   for i,L in parts:out[:,i]-=np.any(hit[:,L],axis=1)
  return out
