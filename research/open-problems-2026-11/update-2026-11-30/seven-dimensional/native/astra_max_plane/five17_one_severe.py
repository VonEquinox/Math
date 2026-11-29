"""Raw 5D 17/7/6 exceptional singleton classification via even two-point incidence inversion modulo3, then all lifts modulo6, remaining 10 dense slots, and all sixteen low-Walsh Fourier equations. Keeps native witnesses separately."""
import sys,json
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement as mr
from five17_zero_severe import E,tr,X,pm,B,inv
from five7_cut_frontier import gen
import numpy as np
A,C,H=gen();ch=np.array([(-1)**s.bit_count()for s in range(1,32)]);Z=ch[:,None]*(1-2*X);W=A@Z;t=A@ch;g={}
for i,(den,*d)in enumerate(H):
 if sum(A[i])<12:g.setdefault((den,tuple(sorted(d))),i)
Q=[]
for typ,i in g.items():
 low=A[i];u=7+int(t[i]);e=int(sum(low))-1
 if abs(u)>e or (e-u)%2:continue
 a=(e-u)//2;b=(e+u)//2;sh=(t[i]-W[i])//2;assert np.all(2*sh==t[i]-W[i]);M=np.array(list(mr(tr,a)),dtype=int).reshape(-1,a)if a else np.empty((1,0),dtype=int);D=X[M-1].sum(axis=1,dtype=int)+sh;xx0=D@inv.T%3;extra=b-xx0.sum(axis=1);cnt=Counter();nc=0
 for j in np.flatnonzero((extra>=0)&(extra%3==0)):
  for zz in mr(range(15),int(extra[j]//3)):
   xx=xx0[j]+3*np.bincount(zz,minlength=15);r=B@xx-D[j]
   if any(r%6):continue
   cnt['mod6']+=1;v=-r//6
   if sum(abs(v))>10 or (sum(v)-10)%2:continue
   cnt['slots']+=1;Q.append((int(i),M[j].tolist(),xx.tolist(),v.tolist()))
 print(typ,'size',sum(low),'top',t[i], 'even odd',b,a,dict(cnt),flush=True)
print('surviving actual low orientations and point configurations',len(Q));Path('/tmp/five171.json').write_text(json.dumps(Q,separators=(',',':')))
