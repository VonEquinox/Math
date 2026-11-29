"""All 4D diagonal quotients attain only the proven actual-cut frontier. Original 19 sheets, Z empty restrictions, C complete cuts, k=7: Z<=4, 3Z-C<=2, C+2Z<=20, C+3Z<=23. The last two are consequences of the true maximum including the exceptional (7,15) endpoint. If Z=4 then C<=11; split hit test is exact original trace cardinality on every quotient."""
from seven19_partition_constraints import allfold
import numpy as np

def constraints(J,profile,threshold=3):
 E=J['graph'];p=E.bit_count();oe=J['profiles'][profile][1];raw=np.concatenate([J['options'][str(i)][:,:127]for i,n in oe]);bits=np.packbits(raw,axis=1,bitorder='little').copy().view('<u8');A=[];d=[];q=np.array([n for i,n in oe]);codes=np.repeat(np.arange(len(oe)),[len(J['options'][str(i)])for i,n in oe]);idx=[np.where(codes==j)[0]for j in range(len(q))]
 for h,inner,_,b in allfold():
  z=(inner&E).bit_count()
  if b!=5 or z<threshold:continue
  h>>=1;size=np.bitwise_count(bits[:,0]&np.uint64(h%2**64))+np.bitwise_count(bits[:,1]&np.uint64(h>>64));lo=(size==0).astype(np.int16);hi=(size==8).astype(np.int16);assert np.all(size<=8)
  for a,y in ((-lo,z-4),(hi-3*lo,-2+3*z-(p-z)),(-hi-2*lo,(p-z)+2*z-20),(-hi-3*lo,(p-z)+3*z-23)):
   if sum(n*int(a[i].min())for n,i in zip(q,idx))>=y:continue
   A.append(a);d.append(y)
 return np.array(A,dtype=np.int16).reshape(-1,len(raw)),np.array(d,dtype=np.int64)
