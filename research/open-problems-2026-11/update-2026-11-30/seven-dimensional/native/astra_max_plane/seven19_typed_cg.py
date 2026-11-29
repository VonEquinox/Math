"""Integer moment intervals: traces of a fixed signature multiset have a common residue; take the round-inside of signed native excess layer bounds. Unlike plain Walsh inequalities this exploits integrality even in the fractional relaxation."""
from functools import cache
from itertools import combinations
import numpy as np
@cache
def features():
 X=np.arange(1,128);ly=np.array([min(x.bit_count(),8-x.bit_count())-1 for x in range(1,128)]);ss=np.array([[1-2*((s&w).bit_count()%2)for s in range(1,128)]for w in range(1,128)],dtype=np.int16);E=list(combinations(range(8),2));pieces=[np.ones(127,dtype=np.int16)]+[(ly==i).astype(np.int16)for i in range(4)]+[((ly%2)==i).astype(np.int16)for i in range(2)]
 pairs=[np.array([((s>>i)^(s>>j))&1 for s in range(1,128)],dtype=np.int16)for i,j in E]; pieces.extend(pairs);out=[]
 for v in pieces:
  for z in ss:
   if np.any(z*v):out.append(z*v)
 return np.array(out,dtype=np.int16),ly
def build(bits,types,quot,rg,ex):
 from seven_graph_joint_price import rowvals
 psi,ly=features();n=len(bits);res=[];rhs=[];seen=set();start=np.asarray(rg,dtype=np.int64);stop0=psi@start;lo=stop0.copy();hi=stop0.copy()
 for t,m0 in enumerate(ex):
  lo+=int(m0)*psi[:,ly==t].min(axis=1);hi+=int(m0)*psi[:,ly==t].max(axis=1)
 # price exact all individual scores in moderate batches
 for begin in range(0,len(psi),72):
  Y=psi[begin:begin+72];a=np.array([rowvals(bits,z).astype(np.int16)for z in Y]);b0=np.zeros(len(Y),dtype=np.int64);top=b0.copy();d=np.zeros(len(Y),dtype=np.int64)
  for j,c in enumerate(quot):
   J=types==j;mn=a[:,J].min(axis=1);a[:,J]-=mn[:,None];b0+=c*mn;top+=c*a[:,J].max(axis=1);d=np.gcd(d,np.gcd.reduce(a[:,J],axis=1))
  rawL=lo[begin:begin+len(Y)]-b0;rawH=hi[begin:begin+len(Y)]-b0
  for j in np.flatnonzero(d>1):
   h=d[j];l=int(-((-rawL[j])//h));u=int(rawH[j]//h)
   if l>u:return [np.zeros(n,dtype=np.int8)],[-1]
   if (rawL[j]%h==0 or l<=0)and(rawH[j]%h==0 or u*h>=top[j]):continue
   v=a[j]//h
   if v.max()>126:continue
   v=v.astype(np.int8)
   if l>0 and rawL[j]%h:
    k=(int(-l),(-v).tobytes())
    if k not in seen:res.append(-v);rhs.append(-l);seen.add(k)
   if u*h<top[j] and rawH[j]%h:
    k=(int(u),v.tobytes())
    if k not in seen:res.append(v);rhs.append(u);seen.add(k)
 return res,rhs
