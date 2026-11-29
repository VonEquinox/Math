"""Fractional small-orbit audit: marked true cut in a 6D 18/7. Count other rows whose restrictions become true 5D cuts, respecting native on/off layer masses. First models normalized 6D maximal+wedges only (cost may grow for a preserved raw restricted trace); do not infer an unconditional negative without remedy."""
from six18_cut_bands import C,P
import numpy as np
from itertools import combinations
from scipy.optimize import linprog,milp,LinearConstraint,Bounds
from collections import Counter
Z=np.array([[s>>i&1 for i in range(5)]for s in range(32)]);S=Z.sum(axis=1);B=np.eye(5,dtype=int)[np.maximum(0,S-1)];B[0]=0;V=np.eye(3,dtype=int)[np.minimum(S,5-S)];rec={};meta={};tot=0
for d,w,*a in C:
 for j,k in combinations(range(7),2):
  aa=[a[i]for i in range(7)if i not in(j,k)];p,q=a[j],a[k];z=Z@aa;on=z==d;off=z+p==d;native=np.r_[on@B,off@V];cc=bool(sorted(aa+[p+q])==[0]*4+[d]*2);cc6=sorted(a)==[0]*5+[d]*2
  if not on.any():continue
  # maximal fallback in no-local-cut class if this pattern restricts to cut: retain all off-cut points (extremal relaxation), but assume restricted proper subtrace occupies a genuine affine slice of 4-cube. This LP is optimistic even for arbitrary actual sheets.
  key=(tuple(native),int(cc),int(cc6));rec[key]=1;meta[key]=(d,*aa,p,q)
H=sorted(rec);V=np.array([q for q,c,c6 in H]);cut=np.array([c for q,c,c6 in H]);c6=np.array([c6 for q,c,c6 in H]);D=np.r_[7*B.sum(axis=0),6*np.bincount(np.minimum(S,5-S))];M=np.r_[V.T,c6[None,:]];need=np.r_[D,6];z=linprog(cut,A_ub=-M,b_ub=-need,A_eq=np.ones((1,len(V))),b_eq=[17],bounds=(0,None));print('normalized six-dimensional real sheets',len(H),'simple fractional local-count optimum',z.fun,'y',z.ineqlin.marginals,'types',[(H[i],v)for i,v in enumerate(z.x)if v>.00001],flush=True)
