from pathlib import Path
from itertools import combinations,combinations_with_replacement
from collections import Counter
from fractions import Fraction as Q
from math import lcm,gcd
import warnings,sys,json
import scipy.optimize as so,numpy as np
from scipy.sparse import csc_matrix
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;I=range(7);S=[(i,)for i in I]+list(combinations(I,2))+list(combinations(I,3));q0=S.index((0,1));R=sorted({tuple(1-u.count(i)for i in I)for u in combinations_with_replacement(I,5)});idx={r:i for i,r in enumerate(R)};X=np.array([[int(sum(r[i] for i in s)==1)for r in R]for s in S],dtype=np.int64);H=[tuple(map(int,l.split()[1:]))for l in(p.parent.parent/'height_spectrum/h5.txt').read_text().splitlines()[1:]];r0=np.bincount([idx[r]for r in H],minlength=462);base=X@r0;assert base[q0]==5 and len(H)==32
# Canonical equality M x=d, all coordinates nonnegative: 462 true sheets, then lower/upper slacks for every triple. Singleton and ordinary pairs are fixed. q objective only.
A=np.vstack((np.ones(462,dtype=np.int64),X[[i for i in range(28)if i!=q0]],X[28:],X[28:]));dim=A.shape[0];M=np.zeros((dim,532),dtype=np.int64);M[:,:462]=A;M[28:63,462:497]=-np.identity(35,dtype=int);M[63:98,497:532]=np.identity(35,dtype=int)
d=np.array([32]+[int(base[j])for j in range(28)if j!=q0]+[13]*35+list(base[28:]),dtype=np.int64);f=np.concatenate((X[q0],np.zeros(70,dtype=int)));opts={'threads':1,'presolve':True}
def integers(v):
 for lim in (100,1000,10000,1000000):
  z=[Q(float(v0)).limit_denominator(lim)if abs(v0)>1e-9 else Q(0)for v0 in v];s=1
  for x in z:s=lcm(s,x.denominator)
  yield s,np.array([int(x*s)for x in z],dtype=object)
def exact_basis(M,d,x):
 import sympy as sp
 nz=np.flatnonzero(x>1e-8)
 if len(nz)>len(d):raise ValueError('not a vertex')
 Me=sp.Matrix(M[:,nz].tolist());bb=sp.Matrix(d.tolist());m,piv=Me.T.rref();assert len(piv)==len(nz);a=Me[list(piv),:];v=a.inv()*bb[list(piv),:];L=1
 for u in v:L=lcm(L,int(u.q))
 w=np.zeros(M.shape[1],dtype=object);w[nz]=[int(u*L)for u in v];assert (M@w==d.astype(object)*L).all()and min(w)>=0;return L,w
z=so.linprog(-f,A_eq=csc_matrix(M),b_eq=d,bounds=(0,None),options=opts);assert z.success;print('FLOAT diagnostic only',-z.fun,flush=True)
for a,w in integers(z.x):
 if min(w)>=0 and(M@w==d.astype(object)*a).all():break
else:a,w=exact_basis(M,d,z.x)
v=int(f@w);print('PRIMAL exact',Q(v,a),'scale',a,'true support',np.count_nonzero(w[:462]),flush=True)
# Dual of max is min d*y subject M.T y>=f. Use equality primal's HiGHS marginals first.
for b,y in integers(-z.eqlin.marginals):
 if min(M.T@y-b*f.astype(object).astype(object))>=0 and int(d@y)*a==b*v:break
else:
 print('DUAL needs exact active basis',flush=True);z2=so.linprog(d,A_ub=-csc_matrix(M.T),b_ub=-f,bounds=(None,None),options=opts)
 for b,y in integers(z2.x):
  if min(M.T@y-b*f.astype(object).astype(object))>=0 and int(d@y)*a==b*v:break
 else:raise Exception('need exact basis')
print('DUAL exact',Q(int(d@y),b),'scale',b,'nonzero',np.count_nonzero(y),'min over all 532 actual columns',min(M.T@y-b*f.astype(object).astype(object)),flush=True);j={'primal_multiplier':int(a),'dual_multiplier':int(b),'true_rows':[[list(R[i]),int(w[i])]for i in range(462)if w[i]],'dual':list(map(int,y)),'h':[v,a]};(p/'h5-fractional-monotone-exact.json').write_text(json.dumps(j,separators=(',',':')))
