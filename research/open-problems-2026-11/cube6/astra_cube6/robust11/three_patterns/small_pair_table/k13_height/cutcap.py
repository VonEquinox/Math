from itertools import combinations
from scipy.optimize import linprog
from math import ceil
import numpy as np
K=13;M=32;F=[0,13,20,24,28,30];harm=[0,60,90,110,125,137]
def parts(z):
 if len(z)==7:yield tuple(z);return
 for j in range(max(z)+2):yield from parts(z+[j])
E=list(combinations(range(7),2));W=[[0],[0,60],[0,30,30],[0,20,10,20],[0,15,5,5,15],[0,12,3,2,3,12]];A=[];b=[];names=[]
for g in parts([0]):
 B=max(g)+1
 if not 2<=B<=6:continue
 dims=B-1;inside=[(i,j)for i,j in E if g[i]==g[j]];V=[int(sum(i<2for i in e))for e in inside];q=all(g[i]!=g[j]for i in(0,1)for j in range(2,7));n=1+(g[0]!=g[1])
 ww=W[dims][min(n,B-n)]if q else 0;need=F[dims] if not q else (K*harm[dims]-ww+59)//60
 z=[V.count(t)for t in (2,1,0)];A.append(z);b.append(M-need);names.append((g,q,n,need))
y=linprog([-1,-10,-10],A_ub=A,b_ub=b,bounds=(0,None));print('universal LP cuts upper',-y.fun,y.x)
for i in np.flatnonzero(y.ineqlin.marginals):print(A[i],b[i],y.ineqlin.marginals[i],names[i])
