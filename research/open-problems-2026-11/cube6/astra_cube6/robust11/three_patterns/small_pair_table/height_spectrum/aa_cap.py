from itertools import combinations
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
import numpy as np,sys
from scipy.optimize import linprog
U={}
for s in range(1,128):
 a=(s&3).bit_count();b=(s>>2).bit_count()
 if a+b>3 or s==3:continue
 U.setdefault((a,b),[]).append(s)
K=sorted(U);V=[U[k]for k in K];m=int(sys.argv[1]);k=int(sys.argv[2]);q=int(sys.argv[3]);sig=set();shape=set()
for l in Path(sys.argv[4]).read_text().splitlines():
 z=list(map(int,l.split()));d=z[0];c=tuple(sorted(z[1:7]+[2*d-sum(z[1:7])]));shape.add((d,c))
for d,c in shape:
 for a,b in set(combinations(c,2)):
  B=list(c);B.remove(a);B.remove(b);C=(a,b)+tuple(B)
  h=int(a+b==d)
  aa=int(a==b==d and not any(B));A=[sum(sum(C[i]for i in range(7)if s>>i&1)==d for s in L)for L in V]
  sig.add(tuple(A+[h,aa]))
Z=np.array(list(sig),int);T=Z[:,:-2].T;n=len(Z);D=list(map(lambda e:k*len(e),V));H=Z[:,-2];E=Z[:,-1];raw=np.array([D]);eq=np.array([np.ones(n),H]);B=np.array([m,q]);print('orbits',K,'native signatures',len(sig),'forced hole',q)
for t in [1,-1]:
 z=linprog(t*E,A_ub=-T,b_ub=-np.array(D),A_eq=eq,b_eq=B,bounds=(0,None),method='highs');assert z.success
 a=[F(x).limit_denominator(1000000)for x in -z.ineqlin.marginals];b=[F(x).limit_denominator(1000000)for x in z.eqlin.marginals];assert min(a)>=0 and all(sum(r*x for r,x in zip(row,a))+b[0]+h*b[1]<=t*v for row,h,v in zip(T.T,H,E));y=sum(x*r for x,r in zip(a,D))+m*b[0]+q*b[1];print('AA direction',t,'exact dual',y,tuple(a),b)
