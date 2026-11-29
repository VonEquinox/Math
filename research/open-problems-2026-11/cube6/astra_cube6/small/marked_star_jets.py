"""Variable-order Hermite interpolation on six-cube, symmetry-reduced. Can the
one unconstrained residual polynomial of bounded degree vanish to all the
orders forced after the six coordinate cut hyperplanes have been factored out?
An existence answer is only a barrier, never a hyperplane-cover construction."""
from itertools import product,permutations,combinations_with_replacement as cwr
from collections import Counter,defaultdict
from math import comb,prod
import numpy as np,sys
n=6;dmax=int(sys.argv[1]) if len(sys.argv)>1 else 12;k=7
m=[e for e in cwr(range(dmax+1),n) if sum(e)<=dmax];m.sort(key=lambda x:(sum(x),x));mi={e:i for i,e in enumerate(m)};d=np.array([sum(e) for e in m]);A=[];rowname=[]
for t in range(1,7):
 h=k-t;aa=[tuple(u)+tuple(z) for u in cwr(range(h),t) for z in cwr(range(h),n-t) if sum(u)+sum(z)<h];i0=len(A);A.extend([np.zeros(len(m),np.int32) for a in aa]);names={a:q for q,a in enumerate(aa)};rowname.extend([(t,a) for a in aa]);
 # Iterate possible exponents on the zero coordinates exactly as prescribed
 # by the jet, enumerate the only remaining monomials (on active one coordinates).
 for q,a in enumerate(aa):
  zz=a[t:];R=dmax-sum(zz);t2=a[:t];v=A[i0+q]
  def go(i,r,u,co):
   if i==t:
    lm=tuple(sorted(u+list(zz)));v[mi[lm]]+=co;return
   for x in range(t2[i],r+1):go(i+1,r-x,u+[x],co*comb(x,t2[i]))
  go(0,R,[],1)
A=np.stack(A).astype(np.int64);print('symmetric monomial columns',len(m),'jet orbits',len(A),'matrix maximum',np.max(A),flush=True)
import sympy as sp
from sympy.polys.matrices import DomainMatrix
for dd in range(8,dmax+1):
 aa=A[:,d<=dd];mm=[e for e in m if sum(e)<=dd];rows=sp.Matrix(aa.tolist());bas=DomainMatrix.from_Matrix(rows).to_field().nullspace().to_Matrix();print('d',dd,'columns',len(mm),'exact nullity',len(bas.tolist()),'constant nonzero?',any(r[0]!=0 for r in bas.tolist()),flush=True)
 for r in bas.tolist():
  if r[0]!=0:
   r=[e/r[0] for e in r];nn=[(p,str(q)) for p,q in zip(mm,r) if q];print('witness sparse symmetric polynomial (not necessarily factorizable)',nn[:40],'total terms',len(nn),flush=True);assert rows*sp.Matrix(r)==sp.zeros(len(A),1);break
