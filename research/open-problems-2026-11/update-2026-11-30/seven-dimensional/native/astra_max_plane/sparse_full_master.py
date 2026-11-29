"""Full-catalog separation heuristics; resulting dual accepted only after exact native streaming verification."""
from pathlib import Path
import sys,numpy as np,subprocess,json,warnings
from scipy.optimize import linprog
from fractions import Fraction as F
from math import comb
warnings.filterwarnings('ignore');N,h=map(int,sys.argv[1:3]);name=sys.argv[3];m=N//2
Q=np.memmap(name,dtype='int64',mode='r').reshape(-1,m);n=len(Q);D=np.array([comb(N,t)for t in range(1,m+1)],dtype=float);rng=np.random.default_rng(12)
 # all near-tail low supports arise late in standard partition order
I=np.unique(np.concatenate([rng.choice(n,min(n,1200),replace=False),np.arange(max(0,n-200),n),np.arange(min(150,n))]));H=sum(1/i for i in range(1,N))
for it in range(30):
 A=Q[I]/D;r=linprog(-np.ones(m),A_ub=A,b_ub=np.ones(len(A)),options=dict(threads=1));assert r.success;u=r.x;y=u/D;v=np.empty(n,dtype=float)
 for j in range(0,n,16384):v[j:j+16384]=Q[j:j+16384]@y
 mx=max(v);tv=sum(u);print('cut',it,len(I),'trial',tv-H,'global',tv/mx-H,flush=True)
 if tv/mx>H+1e-7:
  J=dict(N=N,smin=h,mode='no',weights=np.rint(10**7*u).astype(int).tolist());z=Path('/tmp')/f'sparseExactTrial_N{N}_s{h}.json';z.write_text(json.dumps(J));break
 if mx<=1+1e-8:print('global LP',tv);break
 ids=np.argpartition(-v,min(500,n-1))[:500];I=np.unique(np.concatenate([I,ids[v[ids]>1+1e-9]]))
