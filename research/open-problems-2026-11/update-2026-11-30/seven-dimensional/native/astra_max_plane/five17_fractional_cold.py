"""Independent integer check of exact endpoint 1511/252. Binary parent-splitting orientations may be convexly mixed, with each of 17 rows carrying unit total weight. Requires only the complete 5D raw catalogue and a 2 KiB numerical certificate, not an optimization solver."""
from five17_split_fractional_frontier import arrays,Q,P
from pathlib import Path
import numpy as np,json,gzip
L,T,A=arrays();b,ps,cert,_=json.load(gzip.open(P/'certificate_examples'/'five17_split_fractional_threshold.json.gz','rt'));b=Q(b);j,dx,x,pp=cert;W=np.array(ps,dtype=int);assert W.min()>=0 and min(W.sum(axis=1))>0;t0=np.array([t for t,o in T]);M=np.array([np.max(a@W.T,axis=0)for a in A]);hi=M[t0].sum(axis=1);assert np.all(np.any(hi*b.denominator<=2*W.sum(axis=1)*b.numerator,axis=1));x=np.array(x);i=0;z=np.zeros(16,dtype=int);assert x.min()>=0
for q in t0[j]:
 v=A[q];n=len(v);w=x[i:i+n];assert w.sum()==dx;z+=v.T@w;i+=n
assert len(x)==i and Q(int(min(z)),2*dx)==b;print('PASS global fractional splitting threshold',b,'distance below six',6-b,'price vectors',len(W),'native rational mixture denominator on symmetrized complement pairs',dx,'original complement-averaged denominator at most',2*dx,flush=True)
