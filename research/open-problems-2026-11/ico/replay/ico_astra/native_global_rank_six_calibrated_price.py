"""Every calibrated common linear rank <=6 containing the native rank-four
subspace is cut by a nonzero height functional on the seven-dimensional
reachable Gamma0 span. Dominate ALL possible real functional signs by the
physical half-antipodal pair signs and the exact four-positive dependence at
each native target. For ANY positive weight price, the rank-one source price
maximum on an eligible support is attained with primitive ratios 1 or phi:
normalize max c_i=phi, raise small c_i to 1, and use convexity on every
total ordering of log_phi(c_i) in [0,1]. All real components are covered."""
from native_global_balance_joint_exact import Gp,perm,S,H,X
from native_graph_disconnected_k2_types import *
from itertools import combinations,product
from fractions import Fraction as F
from math import sqrt
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from residual_screen import sub,sign,mul
V=[min(j for j in range(12)if j!=i and not(H[i]&H[j]))for i in range(12)];assert all(V[V[i]]==i for i in range(12));pairs=[(i,j)for i,j in enumerate(V)if i<j];R,H0=getray(0);good=[r for r,h0 in zip(R,H0)if h0];ss0=[tuple(x+y for x,y in zip(good[i],good[j]))for i,j in pairs];assert len(set(ss0))==1
# The common antipodal sum is in the target span: proportional to sum all
# native physical columns, by each coefficient-lift row receiving five each
# of 4 and 4phi, all below the same original source-scale normalization.
assert all(Counter(X[j][i]for j in range(30))=={-1:20,0:5,1:5}for i in range(12))
cand=set()
for q in product((-1,0,1),repeat=6):
 if not any(q):continue
 d=[0]*12
 for (i,j),a in zip(pairs,q):d[i]=a;d[j]=-a
 if all({d[i]for i in range(12)if s>>i&1}=={0}or {1,-1}<={d[i]for i in range(12)if s>>i&1}for s in S):cand.add(tuple(d))
# H3 and functional reversal preserve the exact fixed-weight target.
left=cand.copy();rep=[]
while left:
 q=min(left);o=set()
 for g,r in Gp:
  for sign0 in [-1,1]:
   z=[0]*12
   for i,a in enumerate(q):z[r[i]]=a*sign0
   o.add(tuple(z))
 assert o<=left;left-=o;rep.append((q,len(o)))
E=[(i,j)for i in range(12)for j in range(30)if X[j][i]>=0];phi=(1+sqrt(5))/2;pw=[(1,0),(-1,1),(2,-1),(-3,2)]
def verify(q,data,show=False):
 terms=[]
 for s in range(1,4096):
  I=[i for i in range(12)if s>>i&1];J={j for j,r in enumerate(S)if r&s==s};sig={q[i]for i in I}
  if not J or not(sig=={0}or{-1,1}<=sig):continue
  for U in product((0,1),repeat=len(I)):
   if not max(U):continue # all ones duplicates all zeros after normalization
   h=dict(zip(I,U));f={j:min(X[j][i]-h[i]for i in I)for j in J};terms.append([1/(phi**(X[j][i]-f[j]-h[i]))if i in I and j in J else 0. for i,j in E])
 A0=np.array(terms);ls=np.array(pw);eidx=np.where(A0>.999,0,np.where(A0>.616,1,np.where(A0>0,2,3)));AA=np.where(A0==0,0,ls[eidx,0]);BB=np.where(A0==0,0,ls[eidx,1])
 if data is None:
  lp=linprog(-np.ones(len(E)),A_ub=csr_matrix(A0),b_ub=np.ones(len(A0)),bounds=(0,None),method='highs',options={'threads':1});assert lp.success;w=np.rint(lp.x*1e7).astype(np.int64)
 else:w=np.array(data,dtype=np.int64)
 assert min(w)>=0;total=(int(sum(w)),0);cost0=AA@w;cost1=BB@w;mx=(0,0)
 for a,b in zip(cost0,cost1):
  v=(int(a),int(b))
  if sign(sub(v,mx))>0:mx=v
 rate=total[0]/(mx[0]+mx[1]*phi);lbs=next(i for i in range(1,50)if sign(sub(total,mul((i,0),mx)))<=0)
 print('sign model',q,'integer resource',total,mx,'rate',rate,'rigorous labels >=',lbs,flush=True)
 return w.tolist(),rate,lbs
f=T/'globalBalancedLinearRank6Price.json'
if __name__=='__main__':
 raw=json.load(f.open())if len(sys.argv)>1 else None;out=[];print('nonzero signed physical functionals outer patterns',len(cand),'physical symmetry classes',len(rep),flush=True)
 for k,(q,n) in enumerate(rep):
  w,v,lb=verify(q,None if raw is None else raw[k]['w']);out.append(dict(q=q,orb=n,w=w,lb=lb))
 if raw is None:f.write_text(json.dumps(out,separators=(',',':')))
 print('PASS common linear span rank<=6 fully calibrated full-column shape count at least',min(d['lb']for d in out),flush=True)
