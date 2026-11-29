from pathlib import Path
import numpy as np,sys,itertools
from scipy.optimize import linprog
from itertools import combinations
from collections import Counter
import os
p=Path(__file__).parent;K=int(sys.argv[1]);planes=int(sys.argv[2])
# Import definitions in general script including original independently enumerated max planes
sys.argv=sys.argv[:3]
from enum5_general import T,A,cuts,partsall
wt=np.array([12 if (v.bit_count() in (1,5)) else 3 if (v.bit_count() in (2,4)) else 2 for v in range(1,32)])
w0=A@wt;budget=60*planes-137*K
def weights(m,ids):
 d=np.maximum(0,K-np.array([sum((cuts[i]>>(v-1))&1 for i in ids) for v in range(1,32)]));ok=(60-w0<=budget)
 for limit,ei,xy in partsall:
  if sum(m[j] for j in range(15) if ei>>j&1)==limit:ok&=(T&xy)!=0
 ar=A[ok];ix=np.nonzero(d)[0]
 if not len(ar):return np.zeros(31,int)
 res=linprog(-d[ix],A_ub=ar[:,ix],b_ub=np.ones(len(ar)),bounds=(0,1));assert res.success
 y=np.zeros(31,int);y[ix]=np.maximum(0,np.rint(res.x*1000)).astype(int);assert max(y)<=1001
 return y
with open(p/f'ports-{K}-{planes}.txt','w') as fo:
 for ln in open(p/f'mg-{K}-{planes}.txt'):
  idx,e,*m=map(int,ln.split());v=weights(m,[j for j,z in enumerate(m) for _ in range(z)])
  fo.write(str(idx)+' '+' '.join(map(str,v))+'\n');fo.flush()
