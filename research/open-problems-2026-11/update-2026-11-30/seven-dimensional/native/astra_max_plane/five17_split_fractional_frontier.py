"""Exact optimal *fractional* off-cut service achievable by any source 5D17/7/6cut template; disjoint 16 complement classes. Each rational primal and dual independently multiplied back; numerical search used only to propose the rationals. Output full family price certificate and a maximizing primitive source/mix."""
from five17_single_lift import systems
from five17_raw_template_library import P
from scipy.optimize import linprog
from fractions import Fraction as Q
from math import lcm
from collections import Counter
from pathlib import Path
import json,gzip,numpy as np,sys
def arrays():
 L,T=systems();Z=np.array([[s>>i&1 for i in range(5)]for s in range(32)],dtype=int);a=[]
 for d,*v in L:
  z=Z@v[:5];u=np.stack([z==s for s in sorted(set(z))]).astype(int);h=u[:,:16]+u[:,16:][:,::-1];a.append(np.unique(h,axis=0))
 return L,T,a
def rat(x):
 t=[Q(float(max(0,j))).limit_denominator(300000)for j in x];d=lcm(*(q.denominator for q in t));return np.array([int(q*d)for q in t],dtype=np.int64),d
def run():
 L,T,A=arrays();W=[];counts=Counter();best=None;winners=[]
 for k,(t,o)in enumerate(T):
  aq=[A[j]for j in t];V=np.vstack(aq);n=len(V);ix=np.repeat(np.arange(17),[len(a)for a in aq]);G=np.eye(17,dtype=int)[ix].T
  z=linprog(np.r_[np.zeros(n),-1],A_ub=np.c_[-V.T,np.ones(16)],b_ub=np.zeros(16),A_eq=np.c_[G,np.zeros(17)],b_eq=np.ones(17),bounds=(0,None),options={'threads':1})
  assert z.success;x,dx=rat(z.x[:-1]);p,dp=rat(-z.ineqlin.marginals);assert np.all(G@x==dx)and sum(p)==dp and min(x)>=0 and min(p)>=0
  lo=Q(int((V.T@x).min()),2*dx);hi=Q(sum(int((a@p).max())for a in aq),2*dp);assert lo==hi;(W if True else []).append([int(y)for y in p]);counts[str(lo)]+=1
  if best is None or lo>best:best=lo;wins=[k];rec=[int(k),int(dx),list(map(int,x)),list(map(int,p))]
  elif lo==best:wins.append(k)
 print('exact extrema',min(Q(s)for s in counts),best,'classes at best',len(wins),wins,'spectrum length',len(counts),flush=True)
 # Compress the global upper only; not all the individually optimal prices are necessary.
 U=np.array(sorted(set(tuple(w)for w in W)),dtype=np.int64);R=np.array([t for t,o in T]);xs=np.stack([np.max(a@U.T,axis=0)for a in A]);on=xs[R].sum(axis=1)*best.denominator<=2*best.numerator*U.sum(axis=1);rem=np.ones(len(T),dtype=bool);keep=[]
 while rem.any():
  j=np.argmax(on[rem].sum(axis=0));assert on[rem,j].any();rem&=~on[:,j];keep.append(U[j].tolist())
 out=[str(best),keep,rec,dict(counts)];withfile=P/'certificate_examples'/'five17_split_fractional_threshold.json.gz'
 with gzip.open(withfile,'wt',compresslevel=9)as f:json.dump(out,f,separators=(',',':'))
 print('global upper dictionary',len(keep),'exact primal archived',flush=True)
if __name__=='__main__':run()
