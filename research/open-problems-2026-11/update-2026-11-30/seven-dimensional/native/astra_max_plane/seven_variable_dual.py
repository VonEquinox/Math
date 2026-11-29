"""Proof ledger: bound each individual column multiplicity with integer row prices and an exact sorted-slot maximization. Verify mode uses only integer arithmetic, no numerical optimizer."""
from pathlib import Path
import sys,json,gzip
import numpy as np
def inp(f):
 with open(f)as F:
  t,r,n=map(int,F.readline().split());L=np.fromstring(F.readline(),int,sep=' ');H=np.fromstring(F.readline(),int,sep=' ');ls=[s.split()for s in F]
 M=np.array([[int(i)for i in l[2]]for l in ls]).T;U=np.array([int(l[0])for l in ls]);assert M.shape==(r,n) and len(H)==len(L)==r
 return t,M,U,L,H
def init(A,U,L,H,t):
 H=np.minimum(t,H);L=np.maximum(0,L);U=np.minimum(U,np.where(A!=0,H[:,None],t-L[:,None]).min(axis=0));up=np.flatnonzero(H<t);dn=np.flatnonzero(L>0);B=np.vstack([A[up],-A[dn]]);b=np.r_[H[up],-L[dn]]
 return B,b,U,H,L
def close(A,V,H,L,t):
 return min(V)<0 or sum(V)<t or (A@V<L).any()or(sum(V)-A@V<t-H).any()
def gen(f,fn):
 from scipy.optimize import linprog
 import warnings
 warnings.filterwarnings('ignore');t,A,U,L,H=inp(f);B,b,U,H,L=init(A,U,L,H,t);n=len(U);out=[];V=U.copy();C=np.eye(n);J=np.ones((1,n));F=B.astype(float);E=np.c_[np.zeros(n),U]
 for i,c in enumerate(C):
  q=linprog(-c,A_ub=F,b_ub=b,A_eq=J,b_eq=[t],bounds=E,options=dict(threads=1));assert q.success
  if -q.fun>=U[i]-1e-7:continue
  for scale in [10000,1000000,100000000]:
   h=np.asarray(np.rint(np.maximum(0,-q.ineqlin.marginals)*scale),dtype=np.int64);assert int(h.max(initial=0))*max(len(B),1)*max(t+1,1)<2**61
   v=-h@B;v[i]+=scale;upper=(h@b+sum(sorted((int(w) for w,u in zip(v,U)for _ in range(u)),reverse=True)[:t]))//scale
   if upper<U[i]:
    V[i]=upper;out.append([i,int(upper),scale,[[int(j),int(h[j])]for j in np.flatnonzero(h)]])
    break
  if close(A,V,H,L,t):break
 assert close(A,V,H,L,t),('open',len(V),sum(V>0));openfile=gzip.open if str(fn).endswith('.gz')else open
 with openfile(fn,'wt')as g:json.dump(out,g,separators=(',',':'));g.write('\n')
 return len(out)
def verify(f,fn):
 t,A,U,L,H=inp(f);B,b,U,H,L=init(A,U,L,H,t);openfile=gzip.open if str(fn).endswith('.gz')else open
 with openfile(fn,'rt')as g:rows=json.load(g)
 V=U.copy()
 for i,ub,scale,ys in rows:
  assert scale>0 and 0<=i<len(U) and all(0<=j<len(b)and h>=0 for j,h in ys)
  # Pure Python (unbounded integer) reevaluation with sorted physical slots; no trusting a supplied LP, sign, scale, index or derived bound.
  v=[(scale if k==i else 0)-sum(h*int(B[j,k]) for j,h in ys)for k in range(len(U))];q=sum(h*int(b[j])for j,h in ys)+sum(sorted((z for k,z in enumerate(v)for _ in range(int(U[k]))),reverse=True)[:t]);assert q//scale<=ub
  V[i]=min(V[i],ub)
 assert close(A,V,H,L,t);print(Path(f).name,len(U),len(rows),sum(V>0),int(sum(V)), 'integer verified NO',flush=True)
if __name__=='__main__':
 f,fn=sys.argv[2:];mode=sys.argv[1]
 if mode=='make':gen(f,fn)
 verify(f,fn)
